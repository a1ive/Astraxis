#pragma once

#include "render/accretion_glow_pass.hpp"
#include "render/atmosphere_pass.hpp"
#include "render/aurora_pass.hpp"
#include "render/beam_pass.hpp"
#include "render/belt_pass.hpp"
#include "render/black_hole_pass.hpp"
#include "render/body_pass.hpp"
#include "render/comet_pass.hpp"
#include "render/corona_pass.hpp"
#include "render/disk_pass.hpp"
#include "render/dust_pass.hpp"
#include "render/habitable_zone_pass.hpp"
#include "render/orbit_line_pass.hpp"
#include "render/nebula_pass.hpp"
#include "render/pinwheel_pass.hpp"
#include "render/impact_pass.hpp"
#include "render/jet_pass.hpp"
#include "render/plume_pass.hpp"
#include "render/post_process.hpp"
#include "render/ring_pass.hpp"
#include "render/starfield_pass.hpp"
#include "render/sun_pass.hpp"
#include "render/texture.hpp"
#include "scene/comet.hpp"
#include "scene/star_catalog.hpp"
#include "view/view_options.hpp"

#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include <array>
#include <cstdint>
#include <filesystem>
#include <string>
#include <unordered_map>
#include <vector>

namespace astraxis {

class GpuDevice;
class Scene;
struct Body;
class Simulation;
struct Frame;
struct OutputView;

// A scene's image files decoded ahead of SceneRenderer::load_scene, which then
// only uploads them. Keyed by the asset path as the scene gives it.
struct SceneImages {
    std::unordered_map<std::string, DecodedImage> images;
};

// Decodes the maps load_scene would read for `scene`; it touches no renderer or
// GPU state, so it may run on another thread. `loaded_milky_way` is the map the
// renderer already holds (SceneRenderer::milky_way_path), not decoded again.
SceneImages decode_scene_images(const Scene& scene, const std::filesystem::path& asset_dir,
                                const std::string& loaded_milky_way);

// Draws a Simulation: turns its scene into the passes' draw items, renders
// them into the frame's scene targets and tonemaps the result into its
// swapchain texture. Owns the passes and each scene's GPU resources; knows
// nothing of windows, input or UI. One SceneRenderer can draw to several
// outputs of the same swapchain format, each with its own OutputView.
class SceneRenderer {
public:
    // `output_format`: the outputs' swapchain format.
    bool init(const GpuDevice& gpu, SDL_GPUTextureFormat output_format, const std::filesystem::path& asset_dir);
    void shutdown();
    // Recreates the scene pipelines for the device's current scene format
    // (after GpuDevice::set_msaa).
    bool refresh_pipelines();

    // Replaces the GPU resources of the previous scene (textures, meshes, belts,
    // sky). `output_height` (pixels) sizes the stars of the black-hole lensing sky.
    // Maps missing from `images` (all of them by default) are decoded here.
    void load_scene(const Scene& scene, const ViewOptions& options, uint32_t output_height, SceneImages images = {});
    const std::string& milky_way_path() const { return m_milky_way_path; }

    // Records the frame (its swapchain texture must be present). The host may
    // draw an overlay on the swapchain texture afterwards.
    void render(const Frame& frame, const Simulation& sim, const OutputView& view, const ViewOptions& options);

private:
    // Renders the background (stars, Milky Way) into the lensing cube map,
    // creating it on first use.
    void update_sky_cube(uint32_t output_height, float star_brightness);
    void create_sky_cube();
    void release_body_textures();
    // Traces the (first visible) black hole off-screen; composited in the scene pass.
    void trace_black_hole(SDL_GPUCommandBuffer* cmd, uint32_t width, uint32_t height, float star_brightness,
                          const Simulation& sim, const OutputView& view, BlackHoleTargets& targets);
    // The first visible black hole's jet (Body::jet); false for none.
    bool jet_uniforms(const Simulation& sim, const CameraView& view, JetUniforms& u) const;
    void draw_neutron_star(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const Simulation& sim,
                           const CameraView& view, int index, float blend, float star_brightness);

    void build_body_items(const Simulation& sim, const OutputView& view, const ViewOptions& options, int neutron_star);
    void build_orbit_lines(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    void build_orbit_snapshots(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    void build_magnetic_lines(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    void build_pulsar_lines(const Simulation& sim, const OutputView& view, size_t body_index);
    void build_magnetospheres(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    void build_habitable_zones(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    void build_belt_items(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    void build_comet_items(const Simulation& sim, const OutputView& view, const ViewOptions& options);
    // Returns the strength of the mapping overlay for sky suppression.
    float add_boulders(const Simulation& sim, const CameraView& view);
    void add_accretion_gas(const Simulation& sim, const CameraView& view);
    // A colliding-wind binary's dust spiral: its grains (once per scene) and this frame's look.
    void load_pinwheel(const Scene& scene);
    PinwheelDrawItem pinwheel_item(const Simulation& sim, const OutputView& view) const;
    // Expanding nebulae: their patches (once per scene) and this frame's draws
    // (fills m_nebula_items: a shell each in visible light, or a layer each in
    // the infrared).
    void load_nebulae(const Scene& scene);
    void build_nebula_items(const Simulation& sim, const OutputView& view);
    // Adds the shells of the aurora around body `index`, in its unit-sphere
    // frame. lit: the body's own draw item, for the sun's direction and size.
    void add_aurora_items(const Simulation& sim, const OutputView& view, size_t index, const BodyDrawItem& lit,
                          bool ultraviolet);
    // Star sprites and pulsar beams (fills m_beam_items).
    void draw_stars(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const Simulation& sim, const OutputView& view,
                    int neutron_star, float neutron_star_blend);

    const GpuDevice* m_device = nullptr;
    std::filesystem::path m_asset_dir;

    StarfieldPass m_starfield;
    BodyPass m_bodies;
    AtmospherePass m_atmospheres;
    AuroraPass m_auroras;
    PlumePass m_plumes;
    ImpactPass m_impacts;
    CometPass m_comets;
    DustPass m_dust;
    AccretionGlowPass m_accretion_glow;
    RingPass m_rings;
    HabitableZonePass m_habitable_zones;
    OrbitLinePass m_orbits;
    BeltPass m_belts;
    PinwheelPass m_pinwheel;
    NebulaPass m_nebula;
    SunPass m_sun;
    CoronaPass m_corona;
    DiskPass m_disk;
    BeamPass m_beams;
    BlackHolePass m_black_hole;
    JetPass m_jet;
    PostProcess m_post;

    SDL_GPUTexture* m_sky_cube = nullptr; // starfield cube map for lensing (created on demand)
    SDL_GPUTextureFormat m_sky_cube_format = SDL_GPU_TEXTUREFORMAT_INVALID;
    uint32_t m_sky_cube_size = 0;
    uint32_t m_sky_cube_levels = 1;
    SDL_GPUTexture* m_milky_way = nullptr; // the scene's Milky Way map, if any
    std::string m_milky_way_path;          // and its asset path (kept across scenes that share it)
    uint32_t m_milky_way_width = 0;
    std::vector<CatalogStar> m_catalog;   // the catalog sky (seen from Earth)
    bool m_scene_sky_stars = false;       // the starfield shows the scene's own stars

    // Per scene.
    std::vector<SDL_GPUTexture*> m_body_textures; // per body, may be null
    std::vector<SDL_GPUTexture*> m_ring_textures; // per body: ring profile, may be null
    std::vector<SDL_GPUTexture*> m_night_textures; // per body: night lights, may be null
    std::vector<SDL_GPUTexture*> m_relief_textures; // per body: slopes and water, may be null
    std::vector<SDL_GPUTexture*> m_cloud_textures;  // per body: cloud cover, may be null
    std::vector<SDL_GPUTexture*> m_field_map_textures;      // per body: radial field at the surface, may be null
    std::vector<double> m_field_map_years;                  // per body: BodyMagneticField::model_year of that texture
    std::vector<SDL_GPUTexture*> m_deep_field_map_textures; // per body: the same deeper down, may be null
    std::vector<SDL_GPUTexture*> m_crust_field_map_textures; // per body: of the crust alone, may be null
    std::vector<glm::dvec3> m_tube_line; // scratch for the lines to the moons' footprints
    std::vector<MagnetosphereState> m_magnetosphere_states; // scratch: what build_magnetospheres draws
    std::vector<std::vector<glm::dvec4>> m_magnetosphere_lines;
    std::vector<SDL_GPUTexture*> m_aurora_textures; // per body: Ganymede UV map
    std::vector<int> m_comet_meshes;              // per body: nucleus occlusion BVH
    std::vector<int> m_body_meshes;               // per body: BodyPass mesh index (-1: ellipsoid)
    std::vector<int> m_rotor_meshes;              // per body: its rotor's mesh index (-1: none)
    std::vector<int> m_shape_after_meshes;        // per body: its later shape's mesh index (-1: none)
    std::vector<DustTail> m_dust_tails;           // per body (comets only are updated)
    std::vector<BoundDustTail> m_bound_tails;     // per body (only the comets that have one)
    std::vector<int> m_belt_ids;                  // per scene belt: BeltPass index (-1: not uploaded)
    std::vector<float> m_belt_reference_h;        // per scene belt: median absolute magnitude
    std::vector<double> m_belt_radius_km;         // per scene belt: median semi-major axis
    std::array<glm::vec4, kPinwheelColorCount> m_pinwheel_colors{};         // the scene's pinwheel in false-color
                                                                             // infrared (see PinwheelDrawItem)
    std::array<glm::vec4, kPinwheelColorCount> m_pinwheel_visible_colors{}; // and in visible light
    std::array<float, kPinwheelRadiusCount> m_pinwheel_radius{};            // its distance by age
    std::vector<uint32_t> m_nebula_first;         // per scene nebula: its first patch in the buffer

    // Per-frame scratch.
    std::vector<BodyDrawItem> m_body_items;
    std::vector<RingDrawItem> m_ring_items;
    std::vector<HabitableZone> m_zones;
    std::vector<HabitableZoneDrawItem> m_zone_items;
    std::vector<NebulaDrawItem> m_nebula_items;
    std::vector<AtmosphereDrawItem> m_atmosphere_items;
    std::vector<AuroraDrawItem> m_aurora_items;
    std::vector<PlumeDrawItem> m_plume_items;
    std::vector<PlumeDrawItem> m_accretion_items;
    std::vector<ImpactScarDrawItem> m_impact_scars;
    std::vector<ImpactPlumeDrawItem> m_impact_plumes;
    std::vector<CometDrawItem> m_comet_items;
    std::vector<AtmosphereOptics> m_atmosphere_optics; // per body (BodyDrawItem::atmosphere points here)
    std::vector<BeltDrawItem> m_belt_items;
    std::vector<BeamDrawItem> m_beam_items;
    std::vector<glm::dvec3> m_trail_points;
    std::vector<float> m_trail_fades;
    std::vector<glm::vec4> m_line_points;
};

} // namespace astraxis
