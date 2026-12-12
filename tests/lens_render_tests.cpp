// CPU checks of the lens render decisions. No window or GPU needed.
#include "ephem/kerr_null.hpp"
#include "render/black_hole_bounds.hpp"

#include <cmath>
#include <cstdio>

namespace {

using namespace astraxis;

int failures = 0;

void expect(bool ok, const char* message)
{
    if (!ok) {
        std::fprintf(stderr, "%s\n", message);
        ++failures;
    }
}

BlackHoleUniforms camera(glm::dvec3 position, double sy, double aspect)
{
    const auto frame = static_observer_frame(position, 0.94, {0, 0, -1}, {0, 1, 0}, {1, 0, 0});
    BlackHoleUniforms u;
    u.camera = glm::vec4(glm::vec3(position), 0.94f);
    u.forward = glm::vec4(frame.forward);
    u.right = glm::vec4(frame.right * (sy * aspect));
    u.up = glm::vec4(frame.up * sy);
    u.observer = glm::vec4(frame.u);
    u.up_dir.w = static_cast<float>(sy);
    u.right_dir.w = static_cast<float>(sy * aspect);
    u.params.x = 10000.0f;
    return u;
}

void check_coverage(int w, int h, glm::dvec3 position, double sy)
{
    const auto u = camera(position, sy, double(w) / h);
    const int tw = (w + 1) / 2, th = (h + 1) / 2;
    const LensRect trace = lens_bounds(u, tw, th, 1);
    const LensRect scene = lens_bounds(u, w, h, 4);
    for (int j = 0; j < th; ++j) {
        for (int i = 0; i < tw; ++i) {
            const float x = (2.0f * i + 1.0f) / tw - 1.0f;
            const float y = 1.0f - (2.0f * j + 1.0f) / th;
            const glm::vec2 screen(x * u.right_dir.w, y * u.up_dir.w);
            const glm::vec4 p = (u.forward + x * u.right + y * u.up) /
                                    std::sqrt(1.0f + glm::dot(screen, screen)) - u.observer;
            // b <= b_max is a necessary condition, even on the weak-field path.
            if (glm::length(glm::cross(glm::vec3(u.camera), glm::vec3(p))) > u.params.x * p.w) {
                continue;
            }
            const double px = (i + 0.5) * w / tw, py = (j + 0.5) * h / th;
            if (i < trace.x || i >= trace.x + trace.w || j < trace.y || j >= trace.y + trace.h ||
                scene.x > std::max(0.0, px - 2) || scene.x + scene.w < std::min(double(w), px + 2) ||
                scene.y > std::max(0.0, py - 2) || scene.y + scene.h < std::min(double(h), py + 2)) {
                expect(false, "lens scissor clipped a ray or its bilinear footprint");
                return;
            }
        }
    }
}

void check_cache_key()
{
    auto u = camera({0, 0, 70}, 0.4, 1.8);
    u.targets = {960, 540, 1920, 1080};
    u.flow0.x = 1.0f;
    const auto steady = lens_key(u, 1);
    u.params.w = 30.0f;
    expect(lens_key(u, 1) == steady, "steady hot flows should ignore the disk clock");
    expect(lens_key(u, 2) != steady, "redrawing the sky must invalidate the lens");
    auto changed = u;
    changed.targets.z -= 1.0f;
    expect(lens_key(changed, 1) != steady, "odd resize with the same prepass size");
    changed = u;
    changed.right.x += 0.001f;
    expect(lens_key(changed, 1) != steady, "camera direction changed");
    changed = u;
    changed.stars.y += 0.1f;
    expect(lens_key(changed, 1) != steady, "star brightness changed");
    u.spot1.x = 1.0f;
    const auto flare = lens_key(u, 1);
    expect(flare != steady, "flare started");
    u.spot0.z += 0.01f;
    expect(lens_key(u, 1) != flare, "flare moved");
    u.flow0.x = 0.0f;
    u.params.z = 0.6f;
    const auto disk = lens_key(u, 1);
    u.params.w += 1.0f;
    expect(lens_key(u, 1) != disk, "thin disk rotated");
    u.params.w -= 1.0f;
    u.sky.w = 1.0f;
    expect(lens_key(u, 1) != disk, "frequency shifts changed");
}

} // namespace

int main()
{
    check_cache_key();
    const auto close_rect = lens_bounds(camera({0, 0, 60}, 0.4, 1.8), 1920, 1080, 4);
    expect(close_rect.w == 1920 && close_rect.h == 1080, "near lens must keep the full viewport");
    const auto distant = lens_bounds(camera({0, 0, 100000}, 0.4, 1.8), 1920, 1080, 4);
    expect(distant.w > 0 && distant.w < 480 && distant.h > 0 && distant.h < 480, "far lens should reduce coverage");
    expect(lens_bounds(camera({100000, 0, 10000}, 0.4, 1.8), 1920, 1080, 4).empty(),
           "offscreen lens should skip both draws");
    for (double x : {-0.85, -0.4, 0.0, 0.35, 0.8}) {
        for (double y : {-0.4, 0.0, 0.45}) {
            check_coverage(321, 181, {x * 1e5, y * 1e5, 1e5}, 0.414);
            check_coverage(180, 320, {x * 1e5, y * 1e5, 1e5}, 0.7);
            check_coverage(317, 180, {x * 1e5, y * 1e5, 1e7}, 0.007);
        }
    }
    return failures == 0 ? 0 : 1;
}
