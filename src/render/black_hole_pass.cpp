#include "render/black_hole_pass.hpp"

#include "core/color.hpp"
#include "render/black_hole_bounds.hpp"
#include "render/shader.hpp"
#include "render/texture.hpp"

#include <shaders/black_hole.frag.h>
#include <shaders/black_hole_cached.frag.h>
#include <shaders/black_hole_composite.frag.h>
#include <shaders/black_hole_resolve.frag.h>
#include <shaders/fullscreen.vert.h>
#include <shaders/neutron_star.frag.h>

#include <SDL3/SDL_hints.h>
#include <SDL3/SDL_log.h>

#include <algorithm>
#include <cmath>
#include <vector>

namespace astraxis {

namespace {

constexpr int kLutSize = 256;
constexpr double kLutMinK = 1000.0;
constexpr double kLutMaxK = 40000.0; // the shader maps log(T / 1000 K) / log(40)

// Rays are traced at 1/kTraceDivisor of the scene resolution per axis; the
// composite interpolates them and samples the sky at full resolution, and
// traces again only where neighbouring rays disagree.
constexpr uint32_t kTraceDivisor = 2;
constexpr SDL_GPUTextureFormat kTraceColorFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
constexpr SDL_GPUTextureFormat kTraceSkyFormat = SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT; // directions to ~1e-7

SDL_GPUSampler* create_sampler(SDL_GPUDevice* device, SDL_GPUFilter filter)
{
    SDL_GPUSamplerCreateInfo info = {};
    info.min_filter = filter;
    info.mag_filter = filter;
    info.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    info.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    info.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    info.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    return SDL_CreateGPUSampler(device, &info);
}

// Premultiplied sky at depth zero; opaque hits at the depth of the lens.
SDL_GPUGraphicsPipeline* create_composite_pipeline(SDL_GPUDevice* device, const SceneTargetFormat& format,
                                                   SDL_GPUShader* vs, SDL_GPUShader* fs)
{
    SDL_GPUColorTargetDescription color = {};
    color.format = format.color;
    color.blend_state.enable_blend = true;
    color.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    color.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    color.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    color.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    color.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    color.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo info = {};
    info.vertex_shader = vs;
    info.fragment_shader = fs;
    info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    info.multisample_state.sample_count = format.samples;
    info.depth_stencil_state.enable_depth_test = true;
    info.depth_stencil_state.enable_depth_write = true;
    info.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
    info.target_info.color_target_descriptions = &color;
    info.target_info.num_color_targets = 1;
    info.target_info.has_depth_stencil_target = true;
    info.target_info.depth_stencil_format = format.depth;
    return SDL_CreateGPUGraphicsPipeline(device, &info);
}

} // namespace

bool BlackHolePass::init(SDL_GPUDevice* device, const SceneTargetFormat& format)
{
    m_device = device;
    m_cache = SDL_GetHintBoolean("ASTRAXIS_LENS_CACHE", true);
    m_scissor = SDL_GetHintBoolean("ASTRAXIS_LENS_SCISSOR", true);

    if (!create_pipelines(format)) {
        return false;
    }

    m_linear = create_sampler(device, SDL_GPU_FILTER_LINEAR);
    m_point = create_sampler(device, SDL_GPU_FILTER_NEAREST);
    {
        // Lensing stretches and squeezes the sky: trilinear and anisotropic over its mipmaps.
        SDL_GPUSamplerCreateInfo info = {};
        info.min_filter = SDL_GPU_FILTER_LINEAR;
        info.mag_filter = SDL_GPU_FILTER_LINEAR;
        info.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_LINEAR;
        info.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        info.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        info.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        info.max_anisotropy = 8.0f;
        info.enable_anisotropy = true;
        info.max_lod = 1000.0f;
        m_sky_sampler = SDL_CreateGPUSampler(device, &info);
        info.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        m_milky_way_sampler = SDL_CreateGPUSampler(device, &info);
    }

    // Blackbody chromaticity (linear sRGB, max component 1) on a log temperature axis.
    std::vector<uint8_t> lut(kLutSize * 4);
    for (int i = 0; i < kLutSize; ++i) {
        const double t = kLutMinK * std::pow(kLutMaxK / kLutMinK, static_cast<double>(i) / (kLutSize - 1));
        const glm::dvec3 c = blackbody_linear_srgb(t);
        for (int k = 0; k < 3; ++k) {
            lut[i * 4 + k] = static_cast<uint8_t>(std::lround(std::clamp(c[k], 0.0, 1.0) * 255.0));
        }
        lut[i * 4 + 3] = 255;
    }
    m_blackbody = create_texture_rgba8(device, lut.data(), kLutSize, 1, false);
    return m_linear && m_point && m_sky_sampler && m_milky_way_sampler && m_blackbody;
}

bool BlackHolePass::set_format(const SceneTargetFormat& format)
{
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_resolve_pipeline);
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_cached_pipeline);
    m_resolve_pipeline = nullptr;
    m_cached_pipeline = nullptr;
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_trace_pipeline);
    m_trace_pipeline = nullptr;
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_composite_pipeline);
    m_composite_pipeline = nullptr;
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_neutron_star_pipeline);
    m_neutron_star_pipeline = nullptr;
    return create_pipelines(format);
}

bool BlackHolePass::create_pipelines(const SceneTargetFormat& format)
{
    SDL_GPUDevice* device = m_device;
    SDL_GPUShader* vs = create_shader(
        device, {.dxil = kFullscreenVertDxil, .spirv = kFullscreenVertSpirv, .stage = SDL_GPU_SHADERSTAGE_VERTEX});
    SDL_GPUShader* trace_fs = create_shader(device, {.dxil = kBlackHoleFragDxil,
                                                     .spirv = kBlackHoleFragSpirv,
                                                     .stage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                                                     .num_samplers = 2,
                                                     .num_uniform_buffers = 1});
    SDL_GPUShader* composite_fs = create_shader(device, {.dxil = kBlackHoleCompositeFragDxil,
                                                         .spirv = kBlackHoleCompositeFragSpirv,
                                                         .stage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                                                         .num_samplers = 5,
                                                         .num_storage_buffers = 2,
                                                         .num_uniform_buffers = 1});
    SDL_GPUShader* neutron_star_fs = create_shader(device, {.dxil = kNeutronStarFragDxil,
                                                            .spirv = kNeutronStarFragSpirv,
                                                            .stage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                                                            .num_samplers = 2,
                                                            .num_storage_buffers = 2,
                                                            .num_uniform_buffers = 1});
    if (!vs || !trace_fs || !composite_fs || !neutron_star_fs) {
        SDL_ReleaseGPUShader(device, vs);
        SDL_ReleaseGPUShader(device, trace_fs);
        SDL_ReleaseGPUShader(device, composite_fs);
        SDL_ReleaseGPUShader(device, neutron_star_fs);
        return false;
    }

    // Trace: two plain off-screen targets, no depth, no blending.
    {
        SDL_GPUColorTargetDescription targets[2] = {};
        targets[0].format = kTraceColorFormat;
        targets[1].format = kTraceSkyFormat;

        SDL_GPUGraphicsPipelineCreateInfo info = {};
        info.vertex_shader = vs;
        info.fragment_shader = trace_fs;
        info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
        info.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
        info.target_info.color_target_descriptions = targets;
        info.target_info.num_color_targets = 2;
        m_trace_pipeline = SDL_CreateGPUGraphicsPipeline(device, &info);
    }

    // The optional cache has its own single-sample, unblended resolve and a
    // small scene draw. The direct composite remains available on failure.
    if (m_cache) {
        SDL_GPUShader* resolve = create_shader(device, {.dxil = kBlackHoleResolveFragDxil,
                                                        .spirv = kBlackHoleResolveFragSpirv,
                                                        .stage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                                                        .num_samplers = 5,
                                                        .num_storage_buffers = 2,
                                                        .num_uniform_buffers = 1});
        SDL_GPUShader* cached = create_shader(device, {.dxil = kBlackHoleCachedFragDxil,
                                                       .spirv = kBlackHoleCachedFragSpirv,
                                                       .stage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                                                       .num_samplers = 1,
                                                       .num_uniform_buffers = 1});
        if (resolve && cached) {
            SDL_GPUColorTargetDescription target = {};
            target.format = kTraceColorFormat;
            SDL_GPUGraphicsPipelineCreateInfo info = {};
            info.vertex_shader = vs;
            info.fragment_shader = resolve;
            info.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            info.target_info.color_target_descriptions = &target;
            info.target_info.num_color_targets = 1;
            m_resolve_pipeline = SDL_CreateGPUGraphicsPipeline(device, &info);
            m_cached_pipeline = create_composite_pipeline(device, format, vs, cached);
        }
        SDL_ReleaseGPUShader(device, resolve);
        SDL_ReleaseGPUShader(device, cached);
    }

    m_composite_pipeline = create_composite_pipeline(device, format, vs, composite_fs);
    m_neutron_star_pipeline = create_composite_pipeline(device, format, vs, neutron_star_fs);

    SDL_ReleaseGPUShader(device, vs);
    SDL_ReleaseGPUShader(device, trace_fs);
    SDL_ReleaseGPUShader(device, composite_fs);
    SDL_ReleaseGPUShader(device, neutron_star_fs);
    if (!m_trace_pipeline || !m_composite_pipeline || !m_neutron_star_pipeline) {
        SDL_LogError(SDL_LOG_CATEGORY_GPU, "Gravitational lens pipeline creation failed: %s", SDL_GetError());
        return false;
    }
    return true;
}

void BlackHolePass::shutdown()
{
    if (!m_device) {
        return;
    }
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_resolve_pipeline);
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_cached_pipeline);
    m_resolve_pipeline = nullptr;
    m_cached_pipeline = nullptr;
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_trace_pipeline);
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_composite_pipeline);
    SDL_ReleaseGPUGraphicsPipeline(m_device, m_neutron_star_pipeline);
    SDL_ReleaseGPUSampler(m_device, m_linear);
    SDL_ReleaseGPUSampler(m_device, m_point);
    SDL_ReleaseGPUSampler(m_device, m_sky_sampler);
    SDL_ReleaseGPUSampler(m_device, m_milky_way_sampler);
    SDL_ReleaseGPUTexture(m_device, m_blackbody);
    m_trace_pipeline = nullptr;
    m_composite_pipeline = nullptr;
    m_neutron_star_pipeline = nullptr;
    m_linear = nullptr;
    m_point = nullptr;
    m_sky_sampler = nullptr;
    m_milky_way_sampler = nullptr;
    m_blackbody = nullptr;
    m_device = nullptr;
}

bool BlackHolePass::ensure_targets(BlackHoleTargets& targets, uint32_t width, uint32_t height)
{
    if (targets.color && targets.width == width && targets.height == height) {
        return true;
    }
    SDL_ReleaseGPUTexture(m_device, targets.layer);
    SDL_ReleaseGPUTexture(m_device, targets.color);
    SDL_ReleaseGPUTexture(m_device, targets.sky);
    targets = {};

    SDL_GPUTextureCreateInfo info = {};
    info.type = SDL_GPU_TEXTURETYPE_2D;
    info.width = width;
    info.height = height;
    info.layer_count_or_depth = 1;
    info.num_levels = 1;
    info.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    info.format = kTraceColorFormat;
    targets.color = SDL_CreateGPUTexture(m_device, &info);
    info.format = kTraceSkyFormat;
    targets.sky = SDL_CreateGPUTexture(m_device, &info);
    if (!targets.color || !targets.sky) {
        SDL_LogError(SDL_LOG_CATEGORY_GPU, "Black hole trace targets: %s", SDL_GetError());
        SDL_ReleaseGPUTexture(m_device, targets.color);
        SDL_ReleaseGPUTexture(m_device, targets.sky);
        targets = {};
        return false;
    }
    targets.width = width;
    targets.height = height;
    return true;
}

void BlackHolePass::trace(SDL_GPUCommandBuffer* cmd, uint32_t width, uint32_t height, const BlackHoleUniforms& u,
                          BlackHoleTargets& targets)
{
    targets.work = LensWork::None;
    const uint32_t w = std::max(1u, (width + kTraceDivisor - 1) / kTraceDivisor);
    const uint32_t h = std::max(1u, (height + kTraceDivisor - 1) / kTraceDivisor);
    // Keep the complete targets and viewport: all shader UVs and gradients
    // stay in the original coordinates. Clears also cover the skipped texels.
    const auto bounds = [&](int x, int y, int padding) {
        return m_scissor ? lens_bounds(u, x, y, padding) : LensRect{0, 0, x, y};
    };
    const LensRect trace_rect = bounds(static_cast<int>(w), static_cast<int>(h), 1);
    if (trace_rect.empty() || !m_sky || !ensure_targets(targets, w, h)) {
        return;
    }

    // A composite pixel sees four trace samples and may fetch neighbours
    // for a one-sided gradient. Include two trace texels on either side.
    const LensRect rect = bounds(static_cast<int>(width), static_cast<int>(height), 2 * kTraceDivisor);
    targets.scissor = {rect.x, rect.y, rect.w, rect.h};
    BlackHoleUniforms inputs = u;
    inputs.targets = glm::vec4(static_cast<float>(w), static_cast<float>(h), static_cast<float>(width),
                               static_cast<float>(height));
    const LensKey key = lens_key(inputs, m_sky_revision);
    if (m_cache && targets.valid && targets.key == key) {
        // Only allocate after seeing the very same view twice. Small lenses
        // already have a cheap scissored composite and need no full-size copy.
        targets.work = LensWork::Reuse;
        if (targets.resolved) {
            targets.work = LensWork::Cached;
        } else if (rect.w * double(rect.h) >= 0.25 * width * height && resolve_layer(cmd, targets)) {
            targets.resolved = true;
            targets.work = LensWork::Resolve;
        }
        return;
    }
    targets.valid = false;
    targets.resolved = false;
    targets.key = key;

    SDL_GPUColorTargetInfo color[2] = {};
    color[0].texture = targets.color;
    color[0].load_op = SDL_GPU_LOADOP_CLEAR; // zero where the shader discards (outside the lensed region)
    color[0].store_op = SDL_GPU_STOREOP_STORE;
    color[1].texture = targets.sky;
    color[1].load_op = SDL_GPU_LOADOP_CLEAR;
    color[1].store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, color, 2, nullptr);
    if (!pass) {
        return;
    }
    const SDL_Rect scissor{trace_rect.x, trace_rect.y, trace_rect.w, trace_rect.h};
    SDL_SetGPUScissor(pass, &scissor);
    SDL_BindGPUGraphicsPipeline(pass, m_trace_pipeline);
    const SDL_GPUTextureSamplerBinding bindings[2] = {
        {.texture = m_sky, .sampler = m_sky_sampler},
        {.texture = m_blackbody, .sampler = m_linear},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, bindings, 2);
    SDL_PushGPUFragmentUniformData(cmd, 0, &targets.key.uniforms, sizeof(targets.key.uniforms));
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    SDL_EndGPURenderPass(pass);
    targets.valid = true;
    targets.work = LensWork::Trace;
}

bool BlackHolePass::resolve_layer(SDL_GPUCommandBuffer* cmd, BlackHoleTargets& targets)
{
    if (!m_resolve_pipeline || !m_cached_pipeline || targets.allocation_failed) {
        return false;
    }
    if (!targets.layer) {
        SDL_GPUTextureCreateInfo info = {};
        info.type = SDL_GPU_TEXTURETYPE_2D;
        info.width = static_cast<uint32_t>(targets.key.uniforms.targets.z);
        info.height = static_cast<uint32_t>(targets.key.uniforms.targets.w);
        info.layer_count_or_depth = 1;
        info.num_levels = 1;
        info.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        info.format = kTraceColorFormat;
        targets.layer = SDL_CreateGPUTexture(m_device, &info);
        if (!targets.layer) {
            targets.allocation_failed = true;
            SDL_LogWarn(SDL_LOG_CATEGORY_GPU, "Lens cache unavailable: %s", SDL_GetError());
            return false;
        }
    }
    SDL_GPUColorTargetInfo target = {};
    target.texture = targets.layer;
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(cmd, &target, 1, nullptr);
    if (!pass) {
        return false;
    }
    SDL_SetGPUScissor(pass, &targets.scissor);
    draw_lens(cmd, pass, targets, m_resolve_pipeline);
    SDL_EndGPURenderPass(pass);
    return true;
}

void BlackHolePass::draw_lens(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const BlackHoleTargets& targets,
                              SDL_GPUGraphicsPipeline* pipeline)
{
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    // Without a Milky Way map any texture will do: its brightness is 0.
    const SDL_GPUTextureSamplerBinding bindings[5] = {
        {.texture = m_sky, .sampler = m_sky_sampler},
        {.texture = m_blackbody, .sampler = m_linear},
        {.texture = targets.color, .sampler = m_point},
        {.texture = targets.sky, .sampler = m_point},
        {.texture = m_milky_way ? m_milky_way : m_blackbody, .sampler = m_milky_way_sampler},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, bindings, 5);
    SDL_GPUBuffer* const storage[2] = {m_stars, m_cells};
    SDL_BindGPUFragmentStorageBuffers(pass, 0, storage, 2);
    SDL_PushGPUFragmentUniformData(cmd, 0, &targets.key.uniforms, sizeof(targets.key.uniforms));
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
}

void BlackHolePass::composite(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, BlackHoleTargets& targets)
{
    if (targets.work == LensWork::None) {
        // Do not retain a large layer after switching to a scene without a lens.
        if (targets.layer && targets.key.sky_revision != m_sky_revision) {
            SDL_ReleaseGPUTexture(m_device, targets.layer);
            targets.layer = nullptr;
            targets.resolved = false;
        }
        return;
    }
    const BlackHoleUniforms& u = targets.key.uniforms;
    SDL_SetGPUScissor(pass, &targets.scissor);
    if (targets.resolved && m_cached_pipeline) {
        SDL_BindGPUGraphicsPipeline(pass, m_cached_pipeline);
        const SDL_GPUTextureSamplerBinding binding{targets.layer, m_point};
        SDL_BindGPUFragmentSamplers(pass, 0, &binding, 1);
        SDL_PushGPUFragmentUniformData(cmd, 0, &u.params, sizeof(u.params));
        SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
    } else {
        draw_lens(cmd, pass, targets, m_composite_pipeline);
    }
    // The jet and all subsequent draws share the scene render pass.
    const SDL_Rect full{0, 0, static_cast<int>(u.targets.z), static_cast<int>(u.targets.w)};
    SDL_SetGPUScissor(pass, &full);
    targets.work = LensWork::None;
}

void BlackHolePass::draw_neutron_star(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const NeutronStarUniforms& u)
{
    SDL_BindGPUGraphicsPipeline(pass, m_neutron_star_pipeline);
    const SDL_GPUTextureSamplerBinding bindings[2] = {
        {.texture = m_sky, .sampler = m_sky_sampler},
        {.texture = m_milky_way ? m_milky_way : m_blackbody, .sampler = m_milky_way_sampler},
    };
    SDL_BindGPUFragmentSamplers(pass, 0, bindings, 2);
    SDL_GPUBuffer* const storage[2] = {m_stars, m_cells};
    SDL_BindGPUFragmentStorageBuffers(pass, 0, storage, 2);
    SDL_PushGPUFragmentUniformData(cmd, 0, &u, sizeof(u));
    SDL_DrawGPUPrimitives(pass, 3, 1, 0, 0);
}

} // namespace astraxis
