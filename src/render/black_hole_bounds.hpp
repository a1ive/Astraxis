#pragma once

#include "render/black_hole_uniforms.hpp"

#include <glm/geometric.hpp>

#include <algorithm>
#include <cmath>

namespace astraxis {

struct LensRect {
    int x, y, w, h;
    bool empty() const { return w <= 0 || h <= 0; }
};

// Conservative screen bounds for trace_pixel(), including off-axis cameras.
// If a ray survives the b_eff cutoff, b <= b_max. In the shader's notation,
// pc = (F + x R + y U) / len - observer. Project onto a unit normal to
// both the camera position and U to eliminate y. The remaining affine term
// must satisfy |dot(n, F + x R)| <= len * (b_max * |pc.w| / distance
// + |dot(n, observer)|). Swap R and U for the vertical bounds.
inline LensRect lens_bounds(const BlackHoleUniforms& u, int width, int height, int padding)
{
    const glm::dvec3 cam(u.camera);
    const double distance = glm::length(cam);
    const double b_max = u.params.x;
    const LensRect full{0, 0, width, height};
    if (!(distance > 2.0 * b_max && b_max > 0.0)) {
        return full;
    }
    const double sx = u.right_dir.w;
    const double sy = u.up_dir.w;
    const double max_len = std::sqrt(1.0 + sx * sx + sy * sy);
    const double pt = std::abs(u.observer.w) + std::abs(u.forward.w) + std::abs(u.right.w) + std::abs(u.up.w);
    const auto axis = [&](const glm::dvec3& along, const glm::dvec3& other, int size, int& start, int& extent) {
        const glm::dvec3 normal = glm::cross(cam, other);
        const double length = glm::length(normal);
        if (!(length > 0.0)) {
            return; // degenerate projection: leave this dimension unrestricted
        }
        const glm::dvec3 n = normal / length;
        const double slope = glm::dot(n, along);
        const double intercept = glm::dot(n, glm::dvec3(u.forward));
        // Allow for float normalization, cancellation in the cross product and
        // rounding of the pixel directions even for very narrow fields of view.
        const double limit = max_len * (b_max * pt / distance + std::abs(glm::dot(n, glm::dvec3(u.observer))) + 1e-5);
        if (std::abs(intercept) > limit + std::abs(slope)) {
            extent = 0;
            return;
        }
        if (!(std::abs(slope) > 1e-12)) {
            return;
        }
        const double center = -intercept / slope;
        const double radius = limit / std::abs(slope);
        const double lo = std::clamp(0.5 * (1.0 + center - radius), 0.0, 1.0);
        const double hi = std::clamp(0.5 * (1.0 + center + radius), 0.0, 1.0);
        start = std::max(0, static_cast<int>(std::floor(lo * size)) - padding);
        extent = std::min(size, static_cast<int>(std::ceil(hi * size)) + padding) - start;
    };
    LensRect rect = full;
    axis(glm::dvec3(u.right), glm::dvec3(u.up), width, rect.x, rect.w);
    axis(-glm::dvec3(u.up), glm::dvec3(u.right), height, rect.y, rect.h);
    return rect;
}

} // namespace astraxis
