#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

#include <cstdint>

namespace astraxis {

// Per-frame inputs of shaders/black_hole.hlsli (see there for the meaning),
// shared by the trace prepass and the composite.
// Everything is in the hole's frame (spin and disk normal along +z), in units of M.
// The camera axes are those of its static observer frame (ObserverFrame), as
// covariant 4-vectors (w = t) and as coordinate directions.
struct BlackHoleUniforms {
    glm::vec4 camera{0.0f};      // xyz = camera position, w = spin a
    glm::vec4 right{0.0f};       // right axis * tan(fov/2) * aspect
    glm::vec4 up{0.0f};          // up axis * tan(fov/2)
    glm::vec4 forward{0.0f};     // forward axis
    glm::vec4 observer{0.0f};    // 4-velocity
    glm::vec4 right_dir{0.0f};   // xyz = direction * tan(fov/2) * aspect, w = tan(fov/2) * aspect
    glm::vec4 up_dir{0.0f};      // xyz = direction * tan(fov/2), w = tan(fov/2)
    glm::vec4 forward_dir{0.0f}; // xyz = direction, w = u^t
    glm::mat4 to_sky{1.0f};      // hole frame -> ICRF
    glm::vec4 radii{0.0f};       // r+, disk inner, disk outer, integration radius
    glm::vec4 params{0.0f};      // b_max, depth, disk brightness, disk time
    glm::vec4 disk{0.0f};        // peak temperature, 1 / profile max, max steps, edge fade start
    glm::vec4 targets{0.0f};     // prepass size, scene size (pixels); set by BlackHolePass::trace
    glm::vec4 stars{0.0f};       // sky grid cells per axis, star brightness, Milky Way brightness
    glm::vec4 sky{0.0f};         // largest star dot half size (pixels), largest star magnification,
                                 // uniform disk temperature (1/0), disk frequency shifts (1/0)
    glm::vec4 flow0{0.0f};       // hot flow on (1/0), outer radius, ISCO radius
    glm::vec4 flow1{0.0f};       // optical depth scale, nu_c scale (GHz), T_e0 (1e10 K), observed frequency (GHz)
    glm::vec4 flow2{0.0f};       // display gain, far-view fade
    glm::vec4 spot0{0.0f};       // flare hot spot: orbit radius (M), Gaussian sigma (M), phase now (rad), Omega (per M)
    glm::vec4 spot1{0.0f};       // tau0 x strength (0: none), source temperature (1e10 K), |camera| (M)

    bool operator==(const BlackHoleUniforms&) const = default;
};
static_assert(sizeof(BlackHoleUniforms) <= 4096, "SDL's Vulkan backend limits a uniform binding to 4 KiB");

// Use exactly the shader inputs, including the two target sizes, observer
// frame, flare phase, sky settings and scene resource generation. The clock
// only enters disk_emission() when a luminous thin disk is present.
struct LensKey {
    BlackHoleUniforms uniforms;
    uint64_t sky_revision = 0;

    bool operator==(const LensKey&) const = default;
};

inline LensKey lens_key(BlackHoleUniforms u, uint64_t sky_revision)
{
    if (u.params.z <= 0.0f) {
        u.params.w = 0.0f;
    }
    return {u, sky_revision};
}

} // namespace astraxis
