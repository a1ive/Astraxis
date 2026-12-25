#include "view/scene_renderer.hpp"

#include "core/color.hpp"
#include "core/math.hpp"
#include "core/time.hpp"
#include "ephem/jet.hpp"
#include "ephem/kerr_null.hpp"
#include "ephem/kerr_orbit.hpp"
#include "ephem/schwarzschild_light.hpp"
#include "render/render_output.hpp"
#include "render/texture.hpp"
#include "scene/habitable_zone.hpp"
#include "scene/lensing.hpp"
#include "scene/light_curve.hpp"
#include "scene/pulsar.hpp"
#include "scene/saturn_aurora.hpp"
#include "scene/simulation.hpp"

#include <SDL3/SDL.h>
#include <glm/gtc/matrix_transform.hpp>

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

namespace astraxis {

namespace {

// The brightest remaining photospheric fraction controls the eclipse display.
double solar_visible_fraction(const Scene& scene, const CameraView& view)
{
    const glm::dvec3 sun = scene.sun_position() - view.position;
    const double distance = glm::length(sun);
    const double alpha = std::asin(std::min(1.0, kSunRadiusKm / distance));
    double visible = 1.0;
    const int star = scene.star_index();
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& b = scene.bodies[i];
        if (static_cast<int>(i) == star || !b.visible || b.kind == BodyKind::Ghost) continue;
        const glm::dvec3 p = b.world_position - view.position;
        const double d = glm::length(p);
        if (d <= b.equatorial_radius_km || d >= distance) continue;
        const double angle = std::atan2(glm::length(glm::cross(sun / distance, p / d)),
                                        glm::dot(sun / distance, p / d));
        const double radius = std::asin(std::min(1.0, b.equatorial_radius_km / d));
        visible = std::min(visible, corona_visible_fraction(alpha, radius, angle));
    }
    return visible;
}

CoronaUniforms corona_uniforms(const Scene& scene, const CameraView& view)
{
    CoronaUniforms u;
    if (!scene.corona.enabled) return u;
    const glm::dvec3 camera = view.position - scene.sun_position();
    const double distance = glm::length(camera);
    if (distance <= kSunRadiusKm) return u;
    const double radius_px = kSunRadiusKm / distance * 0.5 * view.viewport.y * view.focal_y;
    if (radius_px < 1.0) return u;
    const bool enhanced = scene.active_event() >= 0 &&
        scene.events[static_cast<size_t>(scene.active_event())].corona_enhanced;
    const double visible = solar_visible_fraction(scene, view);
    // Separate long-exposure enhancement from the physical radiance. Full
    // photospheric visibility keeps the ordinary view below perceptibility.
    const double gain = 6.0 + scene.corona.display_gain / (enhanced ? 1.0 : 1.0 + 1e6 * visible);
    if (gain < 100.0) return u;

    // IAU 2015 solar pole and prime meridian (NAIF pck00011.tpc).
    const double w = (84.176 + 14.1844 * scene.time() / kSecondsPerDay) * kDegToRad;
    const glm::dmat3 solar_to_icrf = iau_pole_frame(286.13 * kDegToRad, 63.87 * kDegToRad) * rotation_z(wrap_two_pi(w));
    const glm::dmat3 to_solar = glm::transpose(solar_to_icrf) * scene.current_transform().axes;
    u.ray_to_solar = glm::mat4(glm::mat3(to_solar)) * glm::inverse(view.view_proj);
    u.camera = glm::vec4(to_solar * camera / kSunRadiusKm, 0.0);
    u.params = glm::vec4(static_cast<float>(gain), static_cast<float>(corona_activity(scene.time())),
                        static_cast<float>(kCoronaOuterRadius), 0.0f);
    // Sunlight's white-light continuum, normalized to its largest component.
    glm::dvec3 tint = blackbody_linear_srgb(5772.0);
    tint /= std::max({tint.x, tint.y, tint.z});
    u.color = glm::vec4(tint, scene.corona.display_gamma);
    u.screen = glm::vec4(view.viewport, 0.0f, 0.0f);

    std::vector<const Body*> occluders;
    const int star = scene.star_index();
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& b = scene.bodies[i];
        const double d = glm::length(b.world_position - view.position);
        if (static_cast<int>(i) == star || !b.visible || b.kind == BodyKind::Ghost ||
            d <= b.equatorial_radius_km || d > distance + kCoronaOuterRadius * kSunRadiusKm) continue;
        if (b.equatorial_radius_km / d * view.focal_y * view.viewport.y < 0.2) continue;
        occluders.push_back(&b);
    }
    std::sort(occluders.begin(), occluders.end(), [&](const Body* a, const Body* b) {
        return a->equatorial_radius_km / glm::length(a->world_position - view.position) >
               b->equatorial_radius_km / glm::length(b->world_position - view.position);
    });
    const size_t count = std::min(occluders.size(), static_cast<size_t>(kCoronaOccluders));
    for (size_t i = 0; i < count; ++i) {
        const Body& b = *occluders[i];
        u.occluders[i] = glm::vec4(to_solar * (b.world_position - view.position) / kSunRadiusKm,
                                  b.equatorial_radius_km / kSunRadiusKm);
    }
    u.params.w = static_cast<float>(count);
    return u;
}

constexpr int kTrailPoints = 2048;
constexpr float kOrbitOpacity = 0.55f;
constexpr double kMagneticLineOpacity = 0.38;
// A pulsar's closed field lines (its open ones take the beam color) and, fainter, its light cylinder.
constexpr glm::vec3 kPulsarClosedColor(0.85f, 0.88f, 0.95f);
constexpr double kLightCylinderOpacity = 0.6;
// Wire surfaces of magnetopauses; the bow shock and a surface shown for comparison are fainter.
constexpr double kMagnetosphereOpacity = 0.42;
constexpr double kBowShockOpacity = 0.6;
constexpr double kMagnetosphereFaint = 0.3;
// Habitable zones: linear radiance, from sRGB green (conservative) and a paler green
// (optimistic); faint, as a wash under the orbits. Close to the camera (closer than a
// fraction of the conservative zone's width) they fade out.
const glm::vec3 kHabitableZoneConservative =
    0.065f * glm::vec3(srgb_to_linear(glm::dvec3(0.30, 0.85, 0.42)));
const glm::vec3 kHabitableZoneOptimistic =
    0.04f * glm::vec3(srgb_to_linear(glm::dvec3(0.40, 0.85, 0.62)));
constexpr double kHabitableZoneNearStart = 0.02;
constexpr double kHabitableZoneNearEnd = 0.2;
// The lines to the moons' footprints: the field line through the moon now, and, brighter, the
// wave on its way down, which ends at the spot.
constexpr double kFieldLineToMoonOpacity = 0.3;
constexpr double kAlfvenWingOpacity = 0.9;
constexpr glm::vec3 kAlfvenWingColor(1.0f, 0.72f, 0.38f);
// An orbit the clock runs through in under kEvenOrbitFastS of real time would
// flicker as its fading tail chases the body around: it is drawn evenly (at
// kEvenOrbitFade), blending back to the fading tail by kEvenOrbitSlowS.
constexpr double kEvenOrbitFastS = 1.0;
constexpr double kEvenOrbitSlowS = 4.0;
constexpr float kEvenOrbitFade = 0.5f;
// Belts keep their configured point brightness while their median radius spans at
// least this many points on screen.
constexpr double kBeltFullRadiusPx = 250.0;
constexpr float kAmbient = 0.012f;
static_assert(kAuroraOvalSamples == AuroraEmission::kOvalSamples);
static_assert(kJovianOvalSamples == JovianAurora::kSamples);
static_assert(kAuroraTableVectors * 4 == kAuroraTableSize);
// Surface radiance of star spheres (linear HDR, times the blackbody color).
constexpr float kStarSurface = 6.0f;
// The nearby surface replaces the resolved star mesh (which starts at 3 px).
// Fade in bending and the illustrative hot spots as its image grows.
constexpr double kNeutronStarMinRadiusPx = 3.0;
constexpr double kNeutronStarFullRadiusPx = 12.0;
// Wavelength at which relative star surfaces (SceneView::relative_star_surfaces) are compared.
constexpr double kStarSurfaceWavelengthNm = 550.0;
// A flare's patch on a star: the display cannot show its real radiance (hundreds of
// times the photosphere's), only white with a glare around it.
constexpr float kFlareSurface = 16.0f;
// With relative star surfaces the hottest is this much fainter than kStarSurface:
// at 6 the tone curve saturates, and a Cepheid's surface dimming to 45% (or a
// 5000 K star beside a 6000 K one) would look the same white.
constexpr float kRelativeStarSurfaceScale = 0.25f;
// Apparent magnitude of the Sun at 1 au (V ~ -26.74); used for bolometric-ish
// apparent brightness m = kSunMagAt1Au - 2.5 log10(L / d_au^2).
constexpr double kSunMagAt1Au = -26.74;
// Body pass styles beyond SurfaceStyle (see body.frag.hlsl).
constexpr int kStyleStar = 2;
constexpr int kStyleBlackHole = 3;
constexpr int kStyleAccretionDisk = 6;
constexpr int kStyleAccretionDonor = 7;
// One turn of an accretion disk's drawn pattern (real seconds, artistic).
constexpr double kAccretionTurnSeconds = 50.0;

// The pattern's turns, wrapped in double so that it stays smooth in a long run.
float accretion_turns(double animation_time)
{
    return static_cast<float>(std::fmod(animation_time / kAccretionTurnSeconds, 1.0));
}

const AccretionDisk* disk_fed_by(const Scene& scene, const Body& donor)
{
    if (!donor.roche || donor.synchronous_with < 0) {
        return nullptr;
    }
    return scene.bodies[static_cast<size_t>(donor.synchronous_with)].accretion_disk.get();
}

// Black hole rendering.
constexpr float kRayIntegrationRadius = 150.0f; // M; rays with b < 0.8 of it are integrated inside it, analytic beyond
// The jet is drawn along straight rays: those passing closer to the hole than about the
// shadow's radius (5.2 M without spin, less on the prograde side) end there.
constexpr float kJetShadowRadiusM = 5.0f;
constexpr glm::vec3 kJetAxisColor{0.62f, 0.66f, 0.74f};
constexpr float kJetAxisOpacity = 0.15f;
constexpr double kKnotHeadroom = 200.0;
constexpr float kRayMaxSteps = 400.0f;
constexpr double kHotFlowFrequencyGhz = 230.0; // black holes' hot flows are seen at 1.3 mm, as by the EHT
constexpr double kHotFlowLightRadiusM = 6.0;   // a hot flow lights orbiting bodies from about its ring (illustrative)
constexpr float kLensEdgeFade = 0.6f;     // fade the lensed region over its outer 40%
// Cap on the brightening of a lensed star: a point source on a caustic would be
// infinitely bright (a real star, having a finite size, stays finite).
constexpr float kMaxStarMagnification = 20.0f;
// Lensed sky where it is squeezed (the stars average out there; elsewhere they are drawn as points).
constexpr uint32_t kSkyCubeSize = 1024;
// Pulsar beams: drawn as long as the camera is far (shorter, and the far end
// could pass behind the camera), and the star flashes when a beam sweeps over
// the camera.
constexpr double kBeamLengthPerDistance = 0.9;
constexpr float kBeamIntensity = 0.6f;
// The radio pulse is an illustrative HDR boost. Applying it after SunPass's
// stellar brightness cap keeps it visible even when the neutron star is close.
constexpr double kBeamFlashGain = 8.0;

double apparent_magnitude(double luminosity_solar, double distance_km)
{
    const double d_au = distance_km / kAuKm;
    return kSunMagAt1Au - 2.5 * std::log10(luminosity_solar / (d_au * d_au));
}

glm::vec3 to_render(const glm::dvec3& world, const glm::dvec3& camera)
{
    return glm::vec3(world - camera);
}

// Plumes (illustrative): base width of a jet, width of an umbrella's canopy
// shell (in the ballistic parameter q, see plume.frag.hlsl), a geyser tail's
// width at its e-folding length, and how far the boxes reach (in scale
// heights / tail lengths).
constexpr double kJetBaseKm = 2.0;
constexpr double kUmbrellaShell = 0.25;
constexpr double kTailWidthKm = 6.0;
constexpr double kJetReach = 4.0;
constexpr double kTailReach = 3.0;

// Comets (illustrative brightness). The total magnitude law gives each coma's
// apparent flux, which is compressed like the catalog stars' (flux^gamma, see
// starfield_pass.cpp) by scaling the luminosity with distance: brightness
// relative to a comet of kCometReferenceMag. Seen from closer than
// kComaNearScales daughter scale lengths, the brightness stays as it is there.
// The ion tail's luminosity is a share of the coma's, raised for tails much
// larger than the coma (and lowered for smaller ones) so that their surface
// brightness relative to the coma is compressed with the same gamma: Halley's
// tail is 10^4 times the area of Giacobini-Zinner's for its light. Comae and
// tails smaller than a few pixels are widened (at the same total flux) so
// that distant comets show as soft spots rather than flickering sub-pixel
// cores.
constexpr double kCometMagnitudeGamma = 0.56;
constexpr double kCometReferenceMag = 5.0;
constexpr double kComaGain = 3.0e-5;  // radiance x solid angle of a reference comet
constexpr double kIonTailShare = 3.0; // tail luminosity / coma luminosity, for a tail of the coma's size
constexpr double kComaNearScales = 10.0;
constexpr double kComaReach = 8.0;    // box half-size, daughter scale lengths
constexpr double kIonTailReach = 3.0; // box length, e-folding lengths
constexpr double kIonTailOpening = 0.03; // tan of the tail's half-opening angle
constexpr double kComaMinPx = 2.0;    // daughter scale length on screen, at least
constexpr double kIonTailMinPx = 1.0; // tail radius on screen, at least
// Dust (illustrative): shares of the coma's luminosity (each tail grain's raised
// with its distance d from the nucleus, by (d / Ld)^(2 (1 - gamma)) beyond the
// gas coma's daughter scale length Ld: the tail's surface brightness falls off
// with distance as compressed as the star magnitudes are), the
// Henyey-Greenstein asymmetry of the scattering (forward-throwing), and the
// splats' growth: the spread of ejection speeds and sizes each grain stands
// for (its own ejection speed x age).
constexpr double kDustComaShare = 0.7;
constexpr double kDustTailShare = 1.0;
constexpr double kBoundTailShare = 0.035; // released once, long ago: faint beside the coma (display choice)
constexpr double kDustAsymmetry = 0.5;
constexpr double kDustSpread = 1.0; // splat sigma growth / (ejection speed x age)
constexpr double kDustMinPx = 1.0;  // splat sigma on screen, at least
// Splats near the camera grow to cover the screen, and thousands of them cost
// far too much fill rate. Beyond kDustThinPx (sigma on screen) a grain is kept
// with probability (kDustThinPx / sigma)^2, by its fixed random number, and
// brightened by the inverse, which keeps the light on average; between
// kDustFadePx and kDustMaxPx they fade out (a faint haze; the analytic dust
// coma still shows the cloud).
constexpr double kDustThinPx = 8.0;
constexpr double kDustFadePx = 150.0;
constexpr double kDustMaxPx = 300.0;

// A colliding-wind binary's dust (scene/pinwheel.hpp, WR 104) in false color:
// grains glow in the color of a black body kPinwheelColorShift times their
// temperature, which moves the near infrared (K band, 2.2 um, where the
// spiral is imaged) into visible light (Wien: wavelength x temperature is
// what counts). A face-on wall is kPinwheelRadiance bright at the scene's
// reference radius (Pinwheel::display_reference_km, else the nucleation
// radius) and fades as its surface brightness (r^-4) to the power
// Pinwheel::display_gamma, compressed like the star magnitudes are.
constexpr double kPinwheelColorShift = 4.0;
constexpr float kPinwheelRadiance = 0.5f;
// From inside, the line of sight crosses every shell and the bright inner walls
// fill the screen: closer to the center than kPinwheelAdaptRadii nucleation
// radii (WR 104: two turns of its spiral), the dust dims in proportion to the
// distance (like an eye adapting).
constexpr double kPinwheelAdaptRadii = 10.0;
// The eye also adapts to the brightest dust in the scene (WR 140's newest
// shell): Simulation::pinwheel_exposure.
// Each grain's patch: sigma as a share of the spacing between grains (0.5
// sums smoothly, ~1% ripple); at least kPinwheelMinPx on screen; skipped below
// kPinwheelCullRadiance at its center (the faint outer turns, far fill rate).
constexpr double kPinwheelPatch = 0.5;
constexpr float kPinwheelMinPx = 0.7f;
constexpr float kPinwheelCullRadiance = 1e-4f;

// An expanding nebula's shell (scene/nebula.hpp, the Homunculus) in scattered
// starlight: a face-on patch at the scene's reference distance, seen at right
// angles to the starlight, is kNebulaRadiance bright; patches are at least
// kNebulaMinPx on screen and skipped below kNebulaCullRadiance. In the
// thermal infrared, a patch of the column seen in visible light at the
// temperature of the first layer at that distance is as bright.
constexpr float kNebulaRadiance = 0.5f;
// Warm dust in false color: a black body kNebulaInfraredShift times the
// grains' temperature, which moves the middle of the infrared band
// (kNebulaInfraredLoNm .. HiNm, 8-25 um) to the middle of the visible one
// (Wien: wavelength x temperature is what counts): 140 K dust orange, 200 K
// near white. The table spans kNebulaThermalLoK .. HiK.
const double kNebulaInfraredShift =
    std::sqrt(kNebulaInfraredLoNm * kNebulaInfraredHiNm / (kVisibleLoNm * kVisibleHiNm));
constexpr double kNebulaThermalLoK = 30.0;
constexpr double kNebulaThermalHiK = 1000.0;
// Close to the stars, deep inside the shell, the eye adapts to them: nearer
// than kNebulaAdaptShare of the shell's extent the shell dims in proportion to
// the distance (a binary's close-up is not lost in the glow of the walls).
constexpr double kNebulaAdaptShare = 0.1;
constexpr float kNebulaMinPx = 0.7f;
constexpr float kNebulaCullRadiance = 1e-4f;

// A disk's ray at the display reference shows this bright (see Disk).
constexpr float kDiskRadiance = 0.12f;
// The millimeter view's false color (sRGB): the orange ALMA images are often shown in.
const glm::dvec3 kDiskMillimeterColor(1.0, 0.62, 0.30);

DiskUniforms disk_uniforms(const Scene& scene, const CameraView& view, double t_tdb)
{
    DiskUniforms u;
    const Disk& disk = scene.disk;
    if (!disk.enabled()) {
        return u;
    }
    const int event = scene.active_event();
    DiskView which = DiskView::Scattered;
    bool r2_scaled = false;
    double event_gain = 1.0;
    if (event >= 0) {
        const SceneEvent& e = scene.events[static_cast<size_t>(event)];
        which = e.nebula_infrared  ? DiskView::Infrared
                : e.disk_millimeter ? DiskView::Millimeter
                : e.disk_gas        ? DiskView::Gas
                                    : DiskView::Scattered;
        r2_scaled = e.disk_r2_scaled && which == DiskView::Scattered && !disk.thick;
        event_gain = e.disk_display_gain;
    }
    // A sample at the reference distance is as bright either way: the same reference.
    const double reference = disk.reference[static_cast<size_t>(which)];
    if (reference <= 0.0) {
        return u;
    }
    const bool thick = disk.thick && which == DiskView::Scattered;
    const Body& star = scene.bodies[static_cast<size_t>(disk.center)];
    const glm::dmat3 to_icrf = scene.current_transform().axes;
    u.ray_to_icrf = glm::mat4(glm::mat3(to_icrf)) * glm::inverse(view.view_proj);
    u.camera = glm::vec4(glm::vec3(to_icrf * (view.position - star.world_position) / kAuKm),
                         static_cast<float>(thick ? kDiskViewThick : static_cast<int>(which)));
    constexpr float kDiskSourceMinPx = 1.4f;
    u.phase_g = glm::vec4(static_cast<float>(disk.phase_g[0]), static_cast<float>(disk.phase_g[1]),
                          static_cast<float>(disk.phase_g[2]), 2.0f * kDiskSourceMinPx / (view.viewport.y * view.focal_y));
    u.phase_w = glm::vec4(static_cast<float>(disk.phase_w[0]), static_cast<float>(disk.phase_w[1]),
                          static_cast<float>(disk.phase_w[2]), static_cast<float>(disk.single_scatter_gain));
    if (r2_scaled) {
        u.display.x = static_cast<float>(1.0 / (disk.display_reference_au * disk.display_reference_au));
    }
    if (which == DiskView::Gas) {
        u.gas = glm::vec4(static_cast<float>(std::sqrt(disk.gas_star_gm_km3_s2 / kAuKm)),
                          static_cast<float>(disk.gas_velocity_km_s), static_cast<float>(disk.clumps.size()), 0.0f);
        for (size_t k = 0; k < disk.clumps.size(); ++k) {
            const DiskClump& clump = disk.clumps[k];
            const double azimuth = disk_clump_azimuth(clump, t_tdb);
            u.clump[k] = glm::vec4(static_cast<float>(std::cos(azimuth)), static_cast<float>(std::sin(azimuth)),
                                   static_cast<float>(clump.radius_au), static_cast<float>(clump.sigma_au));
            u.clump_shape[k] = glm::vec4(static_cast<float>(clump.sigma_deg * kDegToRad),
                                         static_cast<float>(clump.tail_deg * kDegToRad), static_cast<float>(clump.gain), 0.0f);
        }
    }
    u.tint = glm::vec4(glm::vec3(srgb_to_linear(kDiskMillimeterColor)), 1.0f);

    // The components that show in this view, packed.
    int count = 0;
    for (const DiskComponent& c : disk.components) {
        if (thick ? c.tau_per_column <= 0.0 : c.gain[static_cast<size_t>(which)] <= 0.0) {
            continue;
        }
        const size_t k = static_cast<size_t>(count++);
        u.axis_x[k] = glm::vec4(glm::vec3(c.to_icrf[0]), static_cast<float>(c.sigma_au));
        u.axis_y[k] = glm::vec4(glm::vec3(c.to_icrf[1]), static_cast<float>(c.sigma2_au));
        u.axis_z[k] = glm::vec4(glm::vec3(c.to_icrf[2]), static_cast<float>(c.share2));
        u.color[k] = glm::vec4(glm::vec3(c.color), static_cast<float>(c.flare_radius_au));
        u.temperature[k] = glm::vec4(static_cast<float>(c.temperature_k), static_cast<float>(c.temperature_radius_au),
                                     static_cast<float>(c.temperature_index), static_cast<float>(c.flare_index));
        u.asymmetry[k] = glm::vec4(static_cast<float>(c.asymmetry_start_au), static_cast<float>(c.asymmetry_full_au),
                                  static_cast<float>(c.warp_over_radius), static_cast<float>(c.contrast));
        for (int i = 0; i < kDiskRadialCount; ++i) {
            u.table[static_cast<size_t>(i)][static_cast<int>(k)] =
                static_cast<float>(thick ? c.tau_per_column * c.column[static_cast<size_t>(i)]
                                         : c.gain[static_cast<size_t>(which)] * c.column[static_cast<size_t>(i)] / reference);
        }
    }
    for (int i = 0; i < kDiskThermalCount; ++i) {
        const double t = kDiskThermalLoK * std::pow(kDiskThermalHiK / kDiskThermalLoK, static_cast<double>(i) / (kDiskThermalCount - 1));
        u.thermal[static_cast<size_t>(i)] = glm::vec4(glm::vec3(blackbody_linear_srgb(kNebulaInfraredShift * t)),
                                                      static_cast<float>(std::log(nebula_infrared_emission(t))));
    }
    // The table is relative to the reference, so the ray's sum is too.
    const double camera_au = glm::length(glm::dvec3(u.camera));
    const double adapt = std::min(1.0, camera_au / disk.display_adapt_au);
    // A thin disk's table is relative to the reference already.
    const double view_gain = (which == DiskView::Gas ? disk.gas_display_gain : 1.0) * event_gain;
    u.params = glm::vec4(kDiskRadiance * static_cast<float>(adapt * view_gain), static_cast<float>(disk.display_gamma),
                         thick ? static_cast<float>(reference) : 1.0f, static_cast<float>(count));
    u.range = glm::vec4(static_cast<float>(std::log(disk.inner_au)), static_cast<float>(std::log(disk.outer_au)),
                        static_cast<float>(disk.outer_au), 0.0f);

    // What stops a ray: the bodies large enough on screen, the largest first.
    std::vector<const Body*> occluders;
    for (const Body& b : scene.bodies) {
        const double d = glm::length(b.world_position - view.position);
        const bool solid = b.kind == BodyKind::Star || b.kind == BodyKind::Planet;
        // A star too small to see is its sprite, drawn after the disk: cutting the
        // disk's light behind it would leave a dark dot.
        const double least_px = b.kind == BodyKind::Star ? 4.0 : 0.2;
        if (!solid || !b.visible || d <= b.equatorial_radius_km ||
            b.equatorial_radius_km / d * view.focal_y * view.viewport.y < least_px) {
            continue;
        }
        occluders.push_back(&b);
    }
    std::sort(occluders.begin(), occluders.end(), [&](const Body* a, const Body* b) {
        return a->equatorial_radius_km / glm::length(a->world_position - view.position) >
               b->equatorial_radius_km / glm::length(b->world_position - view.position);
    });
    const size_t blockers = std::min(occluders.size(), static_cast<size_t>(kDiskOccluders));
    for (size_t i = 0; i < blockers; ++i) {
        const Body& b = *occluders[i];
        u.occluders[i] = glm::vec4(glm::vec3(to_icrf * (b.world_position - view.position) / kAuKm),
                                   static_cast<float>(b.equatorial_radius_km / kAuKm));
    }
    u.range.w = static_cast<float>(blockers);

    // What shines in the disk in this view.
    int sources = 0;
    for (const DiskSource& s : disk.sources) {
        const double gain = s.gain[static_cast<size_t>(which)];
        const Body& b = scene.bodies[static_cast<size_t>(s.body)];
        if (gain <= 0.0 || !b.visible || sources >= kDiskSources) {
            continue;
        }
        const glm::dvec3 color = which == DiskView::Scattered ? s.color : glm::dvec3(u.tint);
        const size_t k = static_cast<size_t>(sources++);
        u.sources[k] = glm::vec4(glm::vec3(to_icrf * (b.world_position - view.position) / kAuKm),
                                 static_cast<float>(s.sigma_au[static_cast<size_t>(which)]));
        u.source_light[k] = glm::vec4(glm::vec3(color * (static_cast<double>(u.params.x) * std::pow(gain, disk.display_gamma))), 0.0f);
    }
    u.tint.w = static_cast<float>(sources);
    return u;
}

// Henyey-Greenstein phase function (mean 1 over the sphere); `cos_angle` between
// the incoming sunlight and the direction toward the camera (1 = forward).
double dust_phase(double cos_angle)
{
    const double g = kDustAsymmetry;
    return (1.0 - g * g) / std::pow(1.0 + g * g - 2.0 * g * cos_angle, 1.5);
}

glm::dvec3 lat_lon_direction(const glm::dvec2& lat_lon_deg)
{
    const double lat = lat_lon_deg.x * kDegToRad;
    const double lon = lat_lon_deg.y * kDegToRad;
    return glm::dvec3(std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon), std::sin(lat));
}

glm::dvec3 surface_point_toward(const Body& body, const glm::dvec3& dir)
{
    const double lat = std::asin(std::clamp(dir.z, -1.0, 1.0)) / kDegToRad;
    const double lon = std::atan2(dir.y, dir.x) / kDegToRad;
    return body_surface_point(body, lat, lon);
}

// A plume's local frame in the body-fixed frame: origin at the surface point
// in direction `dir`, z along the surface normal, x horizontal toward
// azimuth `x_azimuth_deg` (from north through east; 90 = east), y = z cross x.
struct PlumeFrame {
    glm::dvec3 origin{0.0};
    glm::dmat3 axes{1.0}; // columns x, y, z
};

PlumeFrame plume_frame(const Body& body, const glm::dvec3& dir, double x_azimuth_deg)
{
    PlumeFrame f;
    f.origin = surface_point_toward(body, dir);
    const glm::dvec3 up = body_surface_normal(body, f.origin);
    glm::dvec3 east = glm::cross(glm::dvec3(0.0, 0.0, 1.0), up);
    east = glm::length(east) > 1e-9 ? glm::normalize(east) : glm::dvec3(0.0, 1.0, 0.0);
    const glm::dvec3 north = glm::cross(up, east);
    const double a = x_azimuth_deg * kDegToRad;
    const glm::dvec3 x = std::sin(a) * east + std::cos(a) * north;
    f.axes = glm::dmat3(x, glm::cross(up, x), up);
    return f;
}

// Grows an item's box (local frame) to hold a point widened by `radius`.
void enclose(PlumeDrawItem& item, const glm::dvec3& p, double radius, bool first)
{
    const glm::vec3 lo(p - radius);
    const glm::vec3 hi(p + radius);
    item.box_min = first ? lo : glm::min(item.box_min, lo);
    item.box_max = first ? hi : glm::max(item.box_max, hi);
}

// Glow in the shadow: HST saw "bright pixels" there 2 to 5 minutes after impact, with brightness temperatures of
// 1300 to 1600 K (Hammel 1995), while Galileo's camera saw nothing after the flash (Chapman 1995). Dim.
constexpr double kImpactPlumeGlow = 0.12;      // radiance per unit of optical depth, at first
constexpr double kImpactPlumeGlowS = 120.0;
constexpr double kImpactPlumeGlowK = 1300.0;   // the color, no redder than this
constexpr double kImpactFlashMaxRadiance = 40.0; // the HDR target and the bloom cannot show more
constexpr double kImpactFlashMinPx = 1.6;      // a flash's sigma on screen, at least
constexpr double kImpactFlashFloor = 5.0;      // radiance of the brightest flash at a fast clock, at least
constexpr double kImpactPulseMinWarp = 60.0;   // above this, a flash lasts as long as a second of real time
constexpr double kImpactPulseSeconds = 0.8;

// The draw items of a body's impacts at the current time.
void add_impact_items(const Body& body, double t_tdb, double warp, const glm::dvec3& camera, const glm::dvec3& sun_body,
                      float sun_angular_radius, double px_per_radian, bool plumes,
                      std::vector<ImpactScarDrawItem>& scars, std::vector<ImpactPlumeDrawItem>& out)
{
    double first = std::numeric_limits<double>::infinity();
    for (const ImpactSite& site : body.impacts) {
        first = std::min(first, site.t_tdb);
    }
    const double days = (t_tdb - first) / kSecondsPerDay;
    if (t_tdb <= first || days > kImpactBandDays) {
        return;
    }
    const glm::dmat3 to_body = glm::transpose(body.orientation);
    const glm::dvec3 body_camera = to_body * (camera - body.world_position);
    const glm::dvec3 local_center = glm::dvec3(0.0);

    ImpactScarDrawItem scar;
    scar.model = glm::translate(glm::mat4(1.0f), glm::vec3(body.world_position - camera)) * glm::mat4(glm::mat3(body.orientation));
    scar.to_local = glm::mat3(to_body);
    scar.camera_local = glm::vec3(body_camera);
    scar.sun_direction = glm::vec3(sun_body);
    scar.equatorial_km = static_cast<float>(body.equatorial_radius_km);
    scar.polar_km = static_cast<float>(body.polar_radius_km);
    scar.km_per_radian = static_cast<float>(kImpactRadiusKm);
    scar.band_depth = static_cast<float>(impact_band_depth(days));
    scar.band_south_rad = static_cast<float>((-46.1 - 0.004 * days) * kDegToRad);
    scar.band_north_rad = static_cast<float>((-39.4 + 0.033 * days) * kDegToRad);

    const double pulse_s = warp > kImpactPulseMinWarp ? std::max(50.0, kImpactPulseSeconds * warp) : 0.0;
    for (const ImpactSite& site : body.impacts) {
        const double age = t_tdb - site.t_tdb;
        if (age <= 0.0) {
            continue;
        }
        const ImpactClassParams& params = impact_class_params(site.klass);
        const double depth = params.weight * impact_core_depth(age) * impact_site_fade(params, age);
        if (depth > 1e-3 && scar.site_count < kMaxImpactSites) {
            const int k = scar.site_count++;
            scar.sites[k] = glm::vec4(static_cast<float>(-site.west_lon_deg * kDegToRad),
                                      static_cast<float>(site.lat_deg * kDegToRad), static_cast<float>(age),
                                      static_cast<float>(depth));
            scar.shapes[k] = glm::vec4(static_cast<float>(params.ejecta_km), static_cast<float>(params.core_km),
                                       static_cast<float>(params.expansion_km_s),
                                       static_cast<float>(std::fmod(impact_seed(site) + kTwoPi, kTwoPi) + 16.0 * params.rings));
        }

        if (!plumes) {
            continue;
        }
        const double plume_on = age < impact_plume_end_s() ? 1.0 : 0.0;
        const double flash = pulse_s > 0.0 ? std::exp(-age / pulse_s) * (age < 4.0 * pulse_s ? 1.0 : 0.0)
                                           : impact_flash(age, params.fireball_share);
        if (plume_on <= 0.0 && flash < 1e-3) {
            continue;
        }
        const glm::dvec3 dir = lat_lon_direction(glm::dvec2(site.lat_deg, -site.west_lon_deg));
        const PlumeFrame f = plume_frame(body, dir, 90.0);
        const glm::dmat3 rot = body.orientation * f.axes;
        const glm::dmat3 to_local = glm::transpose(rot);
        const glm::dvec3 place = body.world_position + body.orientation * f.origin;

        ImpactPlumeDrawItem item;
        item.model = glm::translate(glm::mat4(1.0f), glm::vec3(place - camera)) * glm::mat4(glm::mat3(rot));
        item.to_local = glm::mat3(to_local);
        item.camera_local = glm::vec3(to_local * (camera - place));
        item.planet_center = glm::vec3(glm::transpose(f.axes) * (local_center - f.origin));
        item.planet_radius = static_cast<float>(glm::length(f.origin));
        item.sun_direction = glm::vec3(glm::transpose(f.axes) * sun_body);
        item.sun_angular_radius = sun_angular_radius;
        item.age_s = static_cast<float>(age);
        const double top = impact_plume_top_km(age);
        double reach = 0.0;
        if (plume_on > 0.0 && pulse_s <= 0.0) {
            item.extinction_km2 = static_cast<float>(kPlumeExtinctionKm2 * params.plume_weight);
            const glm::dvec3 glow_color =
                blackbody_linear_srgb(std::max(impact_flash_temperature_k(age), kImpactPlumeGlowK));
            item.glow = glm::vec3(glow_color * (kImpactPlumeGlow * std::exp(-age / kImpactPlumeGlowS)));
            reach = kPlumeVMaxKmS * age + 200.0;
        }
        // A flash is at least a few pixels wide. In a fast clock it stands out over the limb and in a hot color.
        item.flash_height_km = static_cast<float>(pulse_s > 0.0 ? 300.0 : impact_fireball_height_km(age));
        item.flash_color = glm::vec3(blackbody_linear_srgb(pulse_s > 0.0 ? 7600.0 : impact_flash_temperature_k(age)));
        const double from_camera = glm::length(camera - place);
        const double min_px = pulse_s > 0.0 ? 2.0 * kImpactFlashMinPx : kImpactFlashMinPx;
        const double sigma = std::max(impact_fireball_sigma_km(age), min_px * from_camera / px_per_radian);
        item.flash_sigma_km = static_cast<float>(sigma);
        // A share of the planet's light, the planet's being about 0.5 pi R^2 in I/F.
        const double share = impact_flash_share(site);
        const double power = share * 0.5 * kPi * body.equatorial_radius_km * body.equatorial_radius_km;
        const double radiance = pulse_s > 0.0 ? std::max(power / (kTwoPi * sigma * sigma), kImpactFlashFloor * share / 0.06)
                                              : std::min(power / (kTwoPi * sigma * sigma), kImpactFlashMaxRadiance);
        item.flash_radiance = static_cast<float>(radiance * flash);
        // Hidden when the planet stands between the camera and the fireball.
        const glm::dvec3 to_flash = glm::dvec3(item.camera_local) * -1.0 + glm::dvec3(0.0, 0.0, item.flash_height_km);
        const double flash_distance = glm::length(to_flash);
        const glm::dvec3 along_flash = to_flash / flash_distance;
        const glm::dvec3 to_planet = glm::dvec3(item.planet_center) - glm::dvec3(item.camera_local);
        const double closest = glm::dot(to_planet, along_flash);
        if (closest > 0.0 && closest < flash_distance) {
            const double miss = glm::length(to_planet - closest * along_flash);
            const double soft = std::max(impact_fireball_sigma_km(age), 1.0);
            const double t_edge = std::clamp((miss - item.planet_radius + soft) / (2.0 * soft), 0.0, 1.0);
            item.flash_unhidden = static_cast<float>(t_edge * t_edge * (3.0 - 2.0 * t_edge));
        }
        const double half = std::max(reach, 5.0 * sigma);
        item.box_min = glm::vec3(static_cast<float>(-half), static_cast<float>(-half), -300.0f);
        item.box_max = glm::vec3(static_cast<float>(half), static_cast<float>(half),
                                 static_cast<float>(std::max(top + 200.0, top + 5.0 * sigma)));
        out.push_back(item);
    }
    if (scar.site_count > 0 || scar.band_depth > 0.0f) {
        scars.push_back(scar);
    }
}

// The draw items of one plume (a geyser has two: column and tail).
// `occluders`: camera-relative centers (xyz) and radii (w).
void add_plume_items(const Body& body, const Plume& plume, const glm::dvec3& camera, const glm::dvec3& sun_body,
                     float sun_angular_radius, const glm::vec4* occluders, int occluder_count,
                     std::vector<PlumeDrawItem>& out)
{
    auto make = [&](PlumeDrawItem::Type type, const PlumeFrame& f) {
        const glm::dmat3 rot = body.orientation * f.axes; // local -> display
        const glm::dmat3 to_local = glm::transpose(rot);
        const glm::dvec3 vent = body.world_position + body.orientation * f.origin;
        PlumeDrawItem item;
        item.type = type;
        item.model = glm::translate(glm::mat4(1.0f), glm::vec3(vent - camera)) * glm::mat4(glm::mat3(rot));
        item.to_local = glm::mat3(to_local);
        item.camera_local = glm::vec3(to_local * (camera - vent));
        item.planet_center = glm::vec3(glm::transpose(f.axes) * -f.origin);
        item.planet_radius = static_cast<float>(glm::length(f.origin));
        item.sun_direction = glm::vec3(glm::transpose(f.axes) * sun_body);
        item.sun_angular_radius = sun_angular_radius;
        for (int k = 0; k < occluder_count && item.occluder_count < kMaxPlumeOccluders; ++k) {
            const glm::dvec3 center = glm::dvec3(glm::vec3(occluders[k])) + camera;
            item.occluders[item.occluder_count++] = glm::vec4(glm::vec3(to_local * (center - vent)), occluders[k].w);
        }
        item.albedo = glm::vec3(plume.albedo);
        item.g = static_cast<float>(plume.g);
        return item;
    };
    const glm::dvec3 dir = lat_lon_direction(plume.lat_lon_deg);
    const double r_planet = glm::length(surface_point_toward(body, dir));
    const double height = plume.height_km;
    const double tau = plume.optical_depth;
    switch (plume.type) {
    case Plume::Type::Umbrella: {
        PlumeDrawItem item = make(PlumeDrawItem::Umbrella, plume_frame(body, dir, 90.0));
        const double rc = plume.radius_km;
        item.shape = glm::vec4(static_cast<float>(height), static_cast<float>(rc), static_cast<float>(kUmbrellaShell), 0.0f);
        // Vertical optical depth through the canopy above the vent: alt = H (1 - q^2)
        // there, so the integral of exp(-q / w) d(alt) is 2 H w^2 (w << 1).
        item.density = static_cast<float>(tau / (2.0 * height * kUmbrellaShell * kUmbrellaShell));
        item.box_min = glm::vec3(-1.05 * rc, -1.05 * rc, -rc * rc / (2.0 * r_planet) - 0.05 * height);
        item.box_max = glm::vec3(1.05 * rc, 1.05 * rc, 1.1 * height);
        out.push_back(item);
        break;
    }
    case Plume::Type::Jets: {
        const glm::dvec3 end = lat_lon_direction(plume.end_lat_lon_deg);
        const PlumeFrame f = plume_frame(body, glm::normalize(dir + end), 90.0);
        PlumeDrawItem item = make(PlumeDrawItem::Jets, f);
        const double spread = std::tan(plume.spread_deg * kDegToRad);
        const double top = kJetReach * height;
        const double top_width = 2.0 * (kJetBaseKm + top * spread);
        item.shape = glm::vec4(static_cast<float>(height), static_cast<float>(spread), static_cast<float>(kJetBaseKm), 0.0f);
        item.density = static_cast<float>(tau / (std::sqrt(kPi) * kJetBaseKm)); // across a jet at its base
        item.jet_count = std::min(plume.count, kMaxPlumeDrawJets);
        for (int k = 0; k < item.jet_count; ++k) {
            const double t = item.jet_count > 1 ? static_cast<double>(k) / (item.jet_count - 1) : 0.5;
            const glm::dvec3 vent = surface_point_toward(body, glm::normalize(glm::mix(dir, end, t)));
            const glm::dvec3 pos = glm::transpose(f.axes) * (vent - f.origin);
            const glm::dvec3 axis = glm::transpose(f.axes) * body_surface_normal(body, vent);
            item.jet_positions[k] = glm::vec4(glm::vec3(pos), 0.0f);
            item.jet_axes[k] = glm::vec4(glm::vec3(axis), 0.0f);
            enclose(item, pos, 2.0 * kJetBaseKm, k == 0);
            enclose(item, pos + top * axis, top_width, false);
        }
        out.push_back(item);
        break;
    }
    case Plume::Type::Geyser: {
        const double rc = plume.radius_km;
        const double density = tau / (std::sqrt(kPi) * rc); // across the column
        PlumeDrawItem column = make(PlumeDrawItem::Column, plume_frame(body, dir, 90.0));
        column.shape = glm::vec4(static_cast<float>(height), static_cast<float>(rc), 0.0f, 0.0f);
        column.density = static_cast<float>(density);
        column.box_min = glm::vec3(-3.0 * rc, -3.0 * rc, -rc);
        column.box_max = glm::vec3(3.0 * rc, 3.0 * rc, height + rc);
        out.push_back(column);
        if (plume.tail_km > 0.0) {
            // Along +x, toward the tail's azimuth.
            PlumeDrawItem tail = make(PlumeDrawItem::Tail, plume_frame(body, dir, plume.tail_azimuth_deg));
            const double length = plume.tail_km;
            const double widening = std::max(kTailWidthKm - rc, 0.0) / length;
            const double reach = kTailReach * length;
            const double end_width = 3.0 * (rc + reach * widening);
            tail.shape = glm::vec4(static_cast<float>(height), static_cast<float>(rc), static_cast<float>(length),
                                   static_cast<float>(widening));
            tail.density = static_cast<float>(density);
            tail.box_min = glm::vec3(-rc, -end_width, height - end_width - reach * reach / (2.0 * r_planet));
            tail.box_max = glm::vec3(reach, end_width, height + end_width);
            out.push_back(tail);
        }
        break;
    }
    }
}

// Seen at a low angle, an inclined ring meets the line of sight far from where
// that crosses the equatorial plane: up to its height times this slope (the
// shader's cap) away.
constexpr double kMaxRingSlope = 1000.0;

// Eccentric, inclined or partial rings, one by one in the body frame (camera:
// camera position in that frame); the annulus is widened to cover them.
void set_ring_bands(const Body& body, const glm::dmat3& body_to_icrf, double t_tdb, const glm::dvec3& camera,
                    RingDrawItem& ring)
{
    static_assert(kMaxShapedRingBands <= kMaxRingBands);
    double inner = body.rings.bands.front().inner_km;
    double outer = 0.0;
    double height = 0.0;
    ring.band_count = static_cast<int>(body.rings.bands.size());
    for (size_t k = 0; k < body.rings.bands.size(); ++k) {
        const RingBand& band = body.rings.bands[k];
        const RingBandShape shape = ring_band_shape(body, band, body_to_icrf, t_tdb);
        const double width = band.outer_km - band.inner_km;
        ring.band_edges[k] = glm::vec4(static_cast<float>(band.inner_km), static_cast<float>(band.outer_km),
                                       static_cast<float>(band.inner_ae_km / band.inner_km),
                                       static_cast<float>(band.outer_ae_km / band.outer_km));
        ring.band_shape[k] = glm::vec4(glm::vec2(shape.periapsis), glm::vec2(shape.node));
        ring.band_optics[k] = glm::vec4(static_cast<float>(band.optical_depth * band.display_gain * band.fade(t_tdb) * width),
                                        static_cast<float>(band.thickness_km / width),
                                        static_cast<float>(shape.arc_center),
                                        static_cast<float>(0.5 * band.arc_length_deg * kDegToRad));
        inner = std::min(inner, band.inner_km - band.inner_ae_km);
        outer = std::max(outer, band.outer_km + band.outer_ae_km);
        height = std::max(height, band.a_sin_i_km);
    }
    const double slope =
        std::min((glm::length(glm::dvec2(camera)) + outer) / std::max(std::abs(camera.z), 1e-9), kMaxRingSlope);
    // 1% more for the antialiased edges.
    const double reach = std::min(height * slope, outer) + 0.01 * outer;
    ring.mesh_inner_km = static_cast<float>(std::max(inner - reach, 0.0));
    ring.mesh_outer_km = static_cast<float>(outer + reach);
}

} // namespace

bool SceneRenderer::init(const GpuDevice& gpu, SDL_GPUTextureFormat output_format, const std::filesystem::path& asset_dir)
{
    m_device = &gpu;
    m_asset_dir = asset_dir;

    std::string catalog_error;
    StarCatalog catalog;
    if (load_star_catalog(m_asset_dir / "stars" / "hyg.csv", catalog, &catalog_error)) {
        m_catalog = catalog_sky(catalog, glm::dvec3(0.0));
    } else {
        SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Star catalog unavailable (%s); using procedural stars",
                    catalog_error.c_str());
    }

    SDL_GPUDevice* device = gpu.device();
    const SceneTargetFormat& format = gpu.scene_format();
    return m_starfield.init(device, format, m_catalog) && m_bodies.init(device, format) &&
           m_rings.init(device, format) && m_habitable_zones.init(device, format) && m_atmospheres.init(device, format) && m_auroras.init(device, format) &&
           m_plumes.init(device, format) && m_impacts.init(device, format) && m_comets.init(device, format) && m_dust.init(device, format) &&
           m_accretion_glow.init(device, format) &&
           m_orbits.init(device, format) && m_belts.init(device, format) && m_pinwheel.init(device, format) &&
           m_nebula.init(device, format) &&
           m_corona.init(device, format) && m_disk.init(device, format) && m_sun.init(device, format) && m_beams.init(device, format) && m_black_hole.init(device, format) && m_jet.init(device, format) &&
           m_post.init(device, format.color, output_format);
}

bool SceneRenderer::refresh_pipelines()
{
    const SceneTargetFormat& format = m_device->scene_format();
    return m_starfield.set_format(format) && m_bodies.set_format(format) && m_rings.set_format(format) &&
           m_habitable_zones.set_format(format) &&
           m_atmospheres.set_format(format) && m_auroras.set_format(format) && m_plumes.set_format(format) && m_impacts.set_format(format) &&
           m_comets.set_format(format) && m_dust.set_format(format) && m_accretion_glow.set_format(format) &&
           m_orbits.set_format(format) &&
           m_belts.set_format(format) && m_pinwheel.set_format(format) && m_nebula.set_format(format) && m_corona.set_format(format) && m_disk.set_format(format) && m_sun.set_format(format) &&
           m_beams.set_format(format) && m_black_hole.set_format(format) && m_jet.set_format(format);
}

void SceneRenderer::shutdown()
{
    if (!m_device) {
        return;
    }
    release_body_textures();
    if (m_sky_cube) {
        SDL_ReleaseGPUTexture(m_device->device(), m_sky_cube);
        m_sky_cube = nullptr;
    }
    if (m_milky_way) {
        SDL_ReleaseGPUTexture(m_device->device(), m_milky_way);
        m_milky_way = nullptr;
    }
    m_milky_way_path.clear();
    m_black_hole.shutdown();
    m_jet.shutdown();
    m_post.shutdown();
    m_beams.shutdown();
    m_sun.shutdown();
    m_corona.shutdown();
    m_disk.shutdown();
    m_orbits.shutdown();
    m_belts.shutdown();
    m_pinwheel.shutdown();
    m_nebula.shutdown();
    m_rings.shutdown();
    m_habitable_zones.shutdown();
    m_atmospheres.shutdown();
    m_auroras.shutdown();
    m_plumes.shutdown();
    m_impacts.shutdown();
    m_comets.shutdown();
    m_dust.shutdown();
    m_accretion_glow.shutdown();
    m_bodies.shutdown();
    m_starfield.shutdown();
    m_device = nullptr;
}

SceneImages decode_scene_images(const Scene& scene, const std::filesystem::path& asset_dir,
                                const std::string& loaded_milky_way)
{
    SceneImages out;
    const auto add = [&](const std::string& path) {
        if (!path.empty() && !out.images.contains(path)) {
            out.images.emplace(path, decode_image(asset_dir / path));
        }
    };
    // As SceneRenderer::load_scene reads them: the other maps only with a surface map.
    for (const Body& body : scene.bodies) {
        if (body.texture.empty()) {
            continue;
        }
        add(body.texture);
        add(body.night_lights.texture);
        add(body.relief.texture);
        add(body.clouds.texture);
    }
    if (scene.sky.milky_way != loaded_milky_way) {
        add(scene.sky.milky_way);
    }
    return out;
}

void SceneRenderer::load_scene(const Scene& scene, const ViewOptions& options, uint32_t output_height,
                               SceneImages images)
{
    SDL_WaitForGPUIdle(m_device->device());
    release_body_textures();
    const auto image = [&](const std::string& path) -> const DecodedImage& {
        auto it = images.images.find(path);
        if (it == images.images.end()) {
            it = images.images.emplace(path, decode_image(m_asset_dir / path)).first;
        }
        return it->second;
    };

    m_dust_tails.assign(scene.bodies.size(), DustTail{});
    m_bound_tails.assign(scene.bodies.size(), BoundDustTail{});
    m_belts.clear();
    m_belt_ids.clear();
    m_belt_reference_h.clear();
    m_belt_radius_km.clear();
    for (const SceneBelt& belt : scene.belts) {
        m_belt_ids.push_back(m_belts.add_belt(belt.elements.data(), static_cast<uint32_t>(belt.size())));
        // Weight 1 at the median H: the typical point keeps the configured brightness.
        std::vector<float> h;
        h.reserve(belt.size());
        for (size_t k = 0; k < belt.size(); ++k) {
            h.push_back(belt.elements[k * SceneBelt::kStride + 6]);
        }
        std::nth_element(h.begin(), h.begin() + static_cast<std::ptrdiff_t>(h.size() / 2), h.end());
        m_belt_reference_h.push_back(h.empty() ? 0.0f : h[h.size() / 2]);
        std::vector<float> a;
        a.reserve(belt.size());
        for (size_t k = 0; k < belt.size(); ++k) {
            a.push_back(belt.elements[k * SceneBelt::kStride]);
        }
        std::nth_element(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(a.size() / 2), a.end());
        m_belt_radius_km.push_back(a.empty() ? 0.0 : a[a.size() / 2] * kAuKm);
    }
    load_pinwheel(scene);
    load_nebulae(scene);
    m_disk.set_star_depth(scene.disk.star_depth, scene.disk.diffuse);
    m_body_textures.assign(scene.bodies.size(), nullptr);
    m_ring_textures.assign(scene.bodies.size(), nullptr);
    m_night_textures.assign(scene.bodies.size(), nullptr);
    m_relief_textures.assign(scene.bodies.size(), nullptr);
    m_cloud_textures.assign(scene.bodies.size(), nullptr);
    m_field_map_textures.assign(scene.bodies.size(), nullptr);
    m_field_map_years.assign(scene.bodies.size(), 0.0);
    m_deep_field_map_textures.assign(scene.bodies.size(), nullptr);
    m_crust_field_map_textures.assign(scene.bodies.size(), nullptr);
    m_aurora_textures.assign(scene.bodies.size(), nullptr);
    m_comets.clear_meshes();
    m_comet_meshes.assign(scene.bodies.size(), -1);
    m_bodies.clear_meshes();
    m_body_meshes.assign(scene.bodies.size(), -1);
    m_rotor_meshes.assign(scene.bodies.size(), -1);
    m_shape_after_meshes.assign(scene.bodies.size(), -1);
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& body = scene.bodies[i];
        if (body.shape) {
            m_body_meshes[i] = m_bodies.add_mesh(body.shape->positions, body.shape->normals, body.shape->albedo,
                                                 body.shape->map_u, body.shape->map_v, body.shape->indices);
        }
        if (body.shape && body.comet.enabled) {
            m_comet_meshes[i] = m_comets.add_mesh(*body.shape);
        }
        if (const ShapeModel* later = body.shape_after.shape.get()) {
            m_shape_after_meshes[i] = m_bodies.add_mesh(later->positions, later->normals, later->albedo, later->map_u,
                                                        later->map_v, later->indices);
        }
        if (const ShapeModel* rotor = body.rotor.shape.get()) {
            m_rotor_meshes[i] = m_bodies.add_mesh(rotor->positions, rotor->normals, rotor->albedo, rotor->map_u,
                                                  rotor->map_v, rotor->indices);
        }
        if (!body.rings.profile.empty()) {
            m_ring_textures[i] = create_profile_texture(m_device->device(), body.rings.profile);
        }
        if (body.aurora.map) {
            const auto pixels = body.aurora.map->texture_rgba();
            m_aurora_textures[i] = create_texture_rgba8(m_device->device(), pixels.data(),
                body.aurora.map->width, body.aurora.map->height, false, true);
            if (!m_aurora_textures[i])
                SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Aurora texture for %s unavailable", body.name.c_str());
        }
        const auto field_map_texture = [&](const FieldMap* map) -> SDL_GPUTexture* {
            if (!map) {
                return nullptr;
            }
            const auto pixels = map->texture_rgba();
            return create_texture_rgba8(m_device->device(), pixels.data(), static_cast<uint32_t>(map->width),
                                        static_cast<uint32_t>(map->height), false, true);
        };
        m_field_map_textures[i] = field_map_texture(body.magnetic_map.surface.get());
        m_field_map_years[i] = body.magnetic_field.model_year;
        m_deep_field_map_textures[i] = field_map_texture(body.magnetic_map.deep.get());
        m_crust_field_map_textures[i] = field_map_texture(body.magnetic_map.crust.get());
        if (body.texture.empty()) {
            continue;
        }
        std::string error;
        m_body_textures[i] = upload_image(m_device->device(), image(body.texture), true, &error);
        if (!m_body_textures[i]) {
            SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Texture for %s unavailable: %s", body.name.c_str(),
                        error.c_str());
        }
        if (!body.night_lights.texture.empty()) {
            m_night_textures[i] = upload_image(m_device->device(), image(body.night_lights.texture), true, &error);
            if (!m_night_textures[i]) {
                SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Night lights for %s unavailable: %s",
                            body.name.c_str(), error.c_str());
            }
        }
        if (!body.relief.texture.empty()) {
            m_relief_textures[i] = upload_image(m_device->device(), image(body.relief.texture), false, &error);
            if (!m_relief_textures[i]) {
                SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Relief map for %s unavailable: %s", body.name.c_str(),
                            error.c_str());
            }
        }
        if (!body.clouds.texture.empty()) {
            m_cloud_textures[i] = upload_image(m_device->device(), image(body.clouds.texture), false, &error);
            if (!m_cloud_textures[i]) {
                SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Clouds for %s unavailable: %s", body.name.c_str(),
                            error.c_str());
            }
        }
    }

    // A scene may bring its own stars (e.g. a globular cluster seen from inside).
    if (!scene.sky.stars.empty()) {
        m_starfield.set_stars(scene.sky.stars);
        m_scene_sky_stars = true;
    } else if (m_scene_sky_stars) {
        m_starfield.set_stars(m_catalog);
        m_scene_sky_stars = false;
    }

    // Most scenes share the same map: keep it loaded across them.
    if (scene.sky.milky_way != m_milky_way_path) {
        m_starfield.set_milky_way(nullptr, 0, 0.0f);
        if (m_milky_way) {
            SDL_ReleaseGPUTexture(m_device->device(), m_milky_way);
            m_milky_way = nullptr;
        }
        m_milky_way_path = scene.sky.milky_way;
        m_milky_way_width = 0;
        if (!m_milky_way_path.empty()) {
            std::string error;
            const DecodedImage& map = image(m_milky_way_path);
            m_milky_way = upload_image(m_device->device(), map, true, &error);
            m_milky_way_width = m_milky_way ? map.width : 0;
            if (!m_milky_way) {
                SDL_LogWarn(SDL_LOG_CATEGORY_APPLICATION, "Milky Way map unavailable: %s", error.c_str());
            }
        }
    }
    m_starfield.set_milky_way(m_milky_way, m_milky_way_width, static_cast<float>(scene.sky.milky_way_brightness));

    for (const Body& body : scene.bodies) {
        if (body.kind == BodyKind::BlackHole || body.neutron_star) {
            update_sky_cube(output_height, options.star_brightness); // the sky differs per scene (Milky Way or not)
            break;
        }
    }
}

void SceneRenderer::update_sky_cube(uint32_t output_height, float star_brightness)
{
    if (!m_sky_cube) {
        create_sky_cube();
        if (!m_sky_cube) {
            return;
        }
    }
    // Match the on-screen stars (screen pixel ~ 2 tan(fov/2) / height). Mipmaps:
    // lensing squeezes the sky, down to all of it in a few pixels near the photon ring.
    const double screen_px = 2.0 * std::tan(22.5 * kDegToRad) / std::max(output_height, 1u);
    m_starfield.render_cubemap(m_sky_cube, m_sky_cube_size, m_sky_cube_levels, m_sky_cube_format, screen_px,
                               star_brightness);
    m_black_hole.set_sky(m_sky_cube);
}

void SceneRenderer::create_sky_cube()
{
    SDL_GPUDevice* device = m_device->device();
    const SDL_GPUTextureUsageFlags usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    SDL_GPUTextureFormat format = SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT;
    const uint32_t size = kSkyCubeSize;
    if (!SDL_GPUTextureSupportsFormat(device, format, SDL_GPU_TEXTURETYPE_CUBE, usage)) {
        format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
    }
    SDL_GPUTextureCreateInfo info = {};
    info.type = SDL_GPU_TEXTURETYPE_CUBE;
    info.format = format;
    info.usage = usage;
    info.width = size;
    info.height = size;
    info.layer_count_or_depth = 6;
    info.num_levels = 1;
    while ((size >> info.num_levels) > 0) {
        ++info.num_levels; // down to 1 x 1
    }
    m_sky_cube = SDL_CreateGPUTexture(device, &info);
    if (!m_sky_cube) {
        SDL_LogError(SDL_LOG_CATEGORY_GPU, "Sky cube map creation failed: %s", SDL_GetError());
        return;
    }
    m_sky_cube_format = format;
    m_sky_cube_size = size;
    m_sky_cube_levels = info.num_levels;
    SDL_LogInfo(SDL_LOG_CATEGORY_GPU, "Sky cube map %u px", size);
}

void SceneRenderer::trace_black_hole(SDL_GPUCommandBuffer* cmd, uint32_t width, uint32_t height, float star_brightness,
                                     const Simulation& sim, const OutputView& output_view, BlackHoleTargets& targets)
{
    if (!m_black_hole.ready()) {
        return;
    }
    const Scene& scene = sim.scene();
    const CameraView& view = output_view.camera;
    const FrameTransform& frame = scene.current_transform();
    // Camera basis (display frame) from the rotation-only view matrix rows.
    const glm::dvec3 right(view.view[0][0], view.view[1][0], view.view[2][0]);
    const glm::dvec3 up(view.view[0][1], view.view[1][1], view.view[2][1]);
    const glm::dvec3 forward(-view.view[0][2], -view.view[1][2], -view.view[2][2]);
    const double tan_half = 1.0 / view.focal_y;
    const double aspect = view.viewport.x / view.viewport.y;

    for (const Body& body : scene.bodies) {
        if (body.kind != BodyKind::BlackHole || !body.visible) {
            continue;
        }
        const double m_km = body.gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
        const double a = body.spin;

        // Hole frame: z along the spin / disk axis.
        const glm::dmat3 hole = black_hole_axes(scene, body); // hole -> display
        const glm::dmat3 to_hole = glm::transpose(hole);

        const glm::dvec3 rel = view.position - body.world_position;
        const double distance = glm::length(rel);

        // Screen directions are angles in the frame of a camera at rest relative to the hole
        // (its own motion is not physical: no aberration).
        const glm::dvec3 cam = to_hole * rel / m_km;
        const ObserverFrame obs = static_observer_frame(cam, a, to_hole * forward, to_hole * up, to_hole * right);
        const double sx = tan_half * aspect;
        const double sy = tan_half;
        BlackHoleUniforms u;
        u.camera = glm::vec4(glm::vec3(cam), static_cast<float>(a));
        u.right = glm::vec4(obs.right * sx);
        u.up = glm::vec4(obs.up * sy);
        u.forward = glm::vec4(obs.forward);
        u.observer = glm::vec4(obs.u);
        u.right_dir = glm::vec4(glm::vec3(obs.right_dir * sx), static_cast<float>(sx));
        u.up_dir = glm::vec4(glm::vec3(obs.up_dir * sy), static_cast<float>(sy));
        u.forward_dir = glm::vec4(glm::vec3(obs.forward_dir), static_cast<float>(obs.ut));
        u.to_sky = glm::mat4(glm::mat3(frame.axes * hole));

        const double r_in = std::max(isco_radius(a), body.disk_inner_m);
        const bool disk = body.disk_outer_m > r_in;
        u.radii = glm::vec4(static_cast<float>(horizon_radius(a)), static_cast<float>(r_in),
                            static_cast<float>(disk ? body.disk_outer_m : 0.0), kRayIntegrationRadius);

        // Lensing region: where the weak-field deflection 4/b exceeds half a pixel.
        const double pixel = 2.0 * tan_half / view.viewport.y;
        const double b_max = std::max(4.0 / (0.5 * pixel), 1.2 * kRayIntegrationRadius);
        const float depth = view.proj[3][2] / static_cast<float>(distance); // reversed-Z: near / distance

        // Peak of the profile r^-3/4 (1 - sqrt(r_in/r))^1/4 is at r = 49/36 r_in
        // (the inner edge stands for the ISCO: the profile vanishes there).
        const double r_peak = 49.0 / 36.0 * r_in;
        const double profile_max = std::pow(r_peak, -0.75) * std::pow(1.0 - std::sqrt(r_in / r_peak), 0.25);
        u.params = glm::vec4(static_cast<float>(b_max), depth, disk ? static_cast<float>(body.disk_brightness) : 0.0f,
                             static_cast<float>(sim.disk_time()));
        u.disk = glm::vec4(static_cast<float>(body.disk_temperature_k), static_cast<float>(1.0 / profile_max),
                           kRayMaxSteps, kLensEdgeFade);
        const SDL_GPUTexture* milky_way = m_starfield.milky_way();
        u.stars = glm::vec4(static_cast<float>(StarfieldPass::kSkyGrid), star_brightness,
                            milky_way ? m_starfield.milky_way_brightness() : 0.0f, 0.0f);
        const int event = scene.active_event();
        const bool shifts = event < 0 || scene.events[static_cast<size_t>(event)].disk_shifts;
        u.sky = glm::vec4(0.5f * m_starfield.max_star_size(), kMaxStarMagnification, body.disk_uniform ? 1.0f : 0.0f,
                          shifts ? 1.0f : 0.0f);
        if (body.hot_flow) {
            // Units of shaders/black_hole.hlsli's flow_step(): GHz, 1e10 K.
            const RiafParams& f = *body.hot_flow;
            constexpr double kElectronCharge = 4.80320471e-10; // esu
            constexpr double kProtonMass = 1.67262192369e-24;  // g
            constexpr double kLightCm = 2.99792458e10;
            constexpr double kBoltzmann = 1.380649e-16;
            constexpr double kNuCPerGauss = 2.7992490e-3; // e / (2 pi m_e c), GHz per gauss
            const double mass_cm = m_km * 1e5;
            const double tau_scale = f.n_e0_cm3 * std::sqrt(2.0) * kPi * kElectronCharge * kElectronCharge * kLightCm /
                                     (6.0 * kBoltzmann) * mass_cm * 1e-19;
            const double b0 = std::sqrt(8.0 * kPi * f.n_e0_cm3 * kProtonMass * kLightCm * kLightCm / (12.0 * f.beta));
            u.flow0 = glm::vec4(1.0f, static_cast<float>(f.outer_m), static_cast<float>(isco_radius(a)), 0.0f);
            u.flow1 = glm::vec4(static_cast<float>(tau_scale), static_cast<float>(kNuCPerGauss * b0),
                                static_cast<float>(f.t_e0_k * 1e-10), static_cast<float>(kHotFlowFrequencyGhz));
            const double ring_pixels = 10.0 * m_km / distance / pixel; // 10 M on screen
            u.flow2 = glm::vec4(static_cast<float>(body.hot_flow_display_gain),
                                static_cast<float>(riaf_far_view_fade(ring_pixels)), 0.0f, 0.0f);

            // A flare's hot spot (scene/flares.hpp, ephem/riaf.hpp HotSpot), faded at high warps.
            const SimClock& clock = sim.clock();
            const std::optional<ActiveFlare> flare = active_flare(body.hot_flow_flares, clock.t_tdb);
            const double strength = flare ? flare->envelope * flare_warp_fade(clock.paused ? 0.0 : clock.warp) : 0.0;
            if (strength > 0.0 && body.flare_t_s_k > 0.0) {
                // The flare's phase is in the frame of hole_frame_from_pole(); this hole frame
                // (black_hole_axes) shares its z and differs by a turn about it.
                const glm::dvec3 x_axis = to_hole * frame.direction_to_display(hole_frame_from_pole(body.pole)[0]);
                const double radius = flare->flare.radius_m;
                const double omega = 1.0 / (radius * std::sqrt(radius) + a); // per M of coordinate time
                const double since_peak_m = (clock.t_tdb - flare->flare.t_peak_tdb) * kSpeedOfLightKmS / m_km;
                const double phase = std::remainder(flare->flare.phase_deg * kDegToRad + std::atan2(x_axis.y, x_axis.x) +
                                                        omega * since_peak_m,
                                                    kTwoPi);
                u.spot0 = glm::vec4(static_cast<float>(radius), static_cast<float>(body.flare_diameter_m / 2.3548200450309493),
                                    static_cast<float>(phase), static_cast<float>(omega));
                u.spot1 = glm::vec4(static_cast<float>(body.flare_tau0 * strength),
                                    static_cast<float>(body.flare_t_s_k * body.flare_display_gain * 1e-10),
                                    static_cast<float>(glm::length(cam)), 0.0f);
            }
        }
        m_black_hole.trace(cmd, width, height, u, targets);
        return; // one hole per scene: the trace targets hold a single result
    }
}

bool SceneRenderer::jet_uniforms(const Simulation& sim, const CameraView& view, JetUniforms& u) const
{
    const Scene& scene = sim.scene();
    for (const Body& body : scene.bodies) {
        if (body.kind != BodyKind::BlackHole || !body.visible || !body.jet) {
            continue;
        }
        const JetParams& p = *body.jet;
        const FrameTransform& frame = scene.current_transform();
        const double m_km = body.gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
        const SkyAxes sky = sky_axes(p.ra_deg, p.dec_deg);

        // Jet frame (ICRF): z along the spin axis' side toward the Earth (the approaching
        // jet), x toward the side the nozzle leans to now.
        glm::dvec3 axis = body.pole;
        if (glm::dot(axis, sky.toward_observer) < 0.0) {
            axis = -axis;
        }
        glm::dvec3 lean = glm::cross(axis, std::abs(axis.z) < 0.9 ? glm::dvec3(0.0, 0.0, 1.0) : glm::dvec3(1.0, 0.0, 0.0));
        const double year = 2000.0 + sim.clock().t_tdb / (kSecondsPerDay * kDaysPerJulianYear);
        if (p.precesses) {
            const glm::dvec3 nozzle = jet_nozzle(p.precession, axis, sky, year);
            lean = nozzle - glm::dot(nozzle, axis) * axis;
        }
        const glm::dvec3 ez = frame.direction_to_display(axis);
        const glm::dvec3 ex = glm::normalize(frame.direction_to_display(lean));
        const glm::dvec3 ey = glm::cross(ez, ex);
        const auto to_jet = [&](const glm::dvec3& v) { return glm::dvec3(glm::dot(v, ex), glm::dot(v, ey), glm::dot(v, ez)); };

        const glm::dvec3 cam = to_jet(view.position - body.world_position) / m_km;
        const double distance = glm::length(cam);
        const glm::dvec3 right(view.view[0][0], view.view[1][0], view.view[2][0]);
        const glm::dvec3 up(view.view[0][1], view.view[1][1], view.view[2][1]);
        const glm::dvec3 forward(-view.view[0][2], -view.view[1][2], -view.view[2][2]);
        const double tan_half = 1.0 / view.focal_y;
        const double aspect = view.viewport.x / view.viewport.y;
        const double pixel = 2.0 * tan_half / view.viewport.y;
        const double min_width = 0.7 * pixel; // radians: a jet thinner than this is spread to it

        u.camera = glm::vec4(glm::vec3(cam), kJetShadowRadiusM);
        u.right = glm::vec4(glm::vec3(to_jet(right) * (tan_half * aspect)), 0.0f);
        u.up = glm::vec4(glm::vec3(to_jet(up) * tan_half), 0.0f);
        u.forward = glm::vec4(glm::vec3(to_jet(forward)), static_cast<float>(min_width));
        const double cone2 = p.cone_slope * p.cone_slope;
        u.shape = glm::vec4(static_cast<float>(p.parabola_k_m), static_cast<float>(cone2), static_cast<float>(p.base_m),
                            static_cast<float>(p.length_m));
        u.speed = glm::vec4(static_cast<float>(p.lorentz_unity_m), static_cast<float>(p.lorentz_index),
                            static_cast<float>(p.gamma_beta_min), static_cast<float>(p.accel_end_m));
        u.speed2 = glm::vec4(static_cast<float>(p.decel_index), static_cast<float>(jet_gamma_beta(p, p.accel_end_m)),
                             static_cast<float>(p.spectral_index), static_cast<float>(jet_profile_area()));
        const double* tilt = p.precession.tilt_m;
        const double tan_tilt = p.precesses ? std::tan(p.precession.half_angle_deg * kDegToRad) : 0.0;
        u.tilt = glm::vec4(static_cast<float>(p.precesses ? p.precession.half_angle_deg * kDegToRad : 0.0),
                           static_cast<float>(p.precesses ? tilt[3] : 0.0), 0.0f, 0.0f);
        const glm::dvec3 outer = to_jet(frame.direction_to_display(p.astrometry.along_m));
        const glm::dvec3 outer_dir = outer.z > 0.0 ? glm::normalize(outer) : glm::dvec3(0.0, 0.0, 1.0);
        if (outer.z > 0.0) {
            u.tilt.z = static_cast<float>(outer.x / outer.z);
            u.tilt.w = static_cast<float>(outer.y / outer.z);
        }
        u.tilt_log = glm::vec4(static_cast<float>(std::log(tilt[0])), static_cast<float>(std::log(tilt[1])),
                               static_cast<float>(std::log(tilt[2])), static_cast<float>(std::log(tilt[3])));
        // Envelopes: 1.4 radii (where the profile ends; squared, 2) of the radius widened to
        // a pixel at up to (camera distance + height) from the camera, plus the lean.
        const double q2 = min_width * min_width;
        const double a_far = 2.0 * (p.parabola_k_m + 2.0 * q2 * distance);
        const double b_far = 2.0 * (cone2 + q2);
        u.envelope = glm::vec4(static_cast<float>(2.0 * a_far), static_cast<float>(2.0 * b_far + 2.0 * tan_tilt * tan_tilt),
                               static_cast<float>(a_far), static_cast<float>(b_far));
        u.envelope2 = glm::vec4(static_cast<float>(4.0 * q2 * distance * distance), 0.0f, 0.0f, 0.0f);
        // The approaching ridge's offsets across the sky, and an envelope that covers them.
        const glm::dvec3 across3 = to_jet(frame.direction_to_display(p.astrometry.across_m));
        const glm::dvec2 across(across3.x, across3.y);
        for (size_t i = 0; i < p.ridge.size(); ++i) {
            u.ridge[i] = glm::vec4(static_cast<float>(p.ridge[i].x), glm::vec2(p.ridge[i].y * across), 0.0f);
        }
        if (!p.ridge.empty()) {
            const double k = jet_ridge_slope_bound(p) * glm::length(across);
            const double z_r = p.ridge.front().x;
            u.envelope3 = glm::vec4(static_cast<float>(2.0 * a_far - 4.0 * k * k * z_r),
                                    static_cast<float>(2.0 * b_far + 2.0 * k * k),
                                    static_cast<float>(2.0 * u.envelope2.x + 2.0 * k * k * z_r * z_r),
                                    static_cast<float>(z_r));
        }

        // Exposure: the approaching jet seen from the Earth as bright at every scale, at the
        // height spanned by half the view; beyond the first knot, by the brightest knot.
        // Its brightness along the jet, and the Doppler boost from other directions, are as
        // modelled.
        const double theta_earth = std::acos(std::clamp(glm::dot(axis, sky.toward_observer), -1.0, 1.0));
        const double boost = 2.0 + p.spectral_index;
        const auto earth_brightness = [&](double zeta) {
            return jet_line_brightness(p, zeta) * std::pow(jet_doppler(p, zeta, theta_earth), boost) / jet_radius(p, zeta);
        };
        const double first = p.knots.empty() ? 0.5 * p.length_m : p.knots.front().start_m;
        const double scale = distance * tan_half; // half the view's height at the hole
        const double zeta = std::clamp(scale, 4.0 * p.base_m, first);
        double reference = earth_brightness(zeta);
        if (!p.knots.empty()) {
            double knots = 0.0;
            for (const JetKnot& k : p.knots) {
                knots = std::max(knots, earth_brightness(0.5 * (k.start_m + k.end_m)));
            }
            // The knots have no bright core above them to leave headroom for (the display
            // gain keeps the inner jet's from saturating): shown kKnotHeadroom times brighter.
            const double blend = glm::smoothstep(std::log(first), std::log(5.0 * first), std::log(scale + 1.0));
            reference = std::exp(std::lerp(std::log(reference), std::log(knots / kKnotHeadroom), blend));
        }
        const int event = scene.active_event();
        const double event_gain = event >= 0 ? scene.events[static_cast<size_t>(event)].jet_display_gain : 1.0;
        const double gain = p.display_gain * event_gain;
        u.color = glm::vec4(glm::vec3(power_law_linear_srgb(p.spectral_index) * gain), static_cast<float>(1.0 / reference));
        u.inner = glm::vec4(static_cast<float>(first), static_cast<float>(jet_radius(p, first)),
                            static_cast<float>(p.knots.size()), static_cast<float>(p.ridge.size()));
        // The exposure and inner jet stay calibrated to the reference apertures.
        // Only the approaching jet has measured compact features and a light curve; a
        // peak not visible yet (or any more) leaves its light to the diffuse jet.
        int count = 0;
        double min_z = p.length_m, max_z = 0.0, bound_radius = 0.0;
        const int body_index = static_cast<int>(&body - scene.bodies.data());
        for (size_t i = 0; i < p.knots.size(); ++i) {
            const JetKnot& k = p.knots[i];
            const double factor = observed_knot_factor(scene.observed_light_curve, body_index, static_cast<int>(i),
                                                       sim.clock().t_tdb);
            u.knots[i] = glm::vec4(k.start_m, k.end_m, k.line_brightness,
                                   k.line_brightness * jet_knot_diffuse_share(p.astrometry, k, year) * factor);
            for (const JetFeature& f : k.features) {
                const double visibility = jet_feature_visibility(p.astrometry, f, year);
                if (visibility <= 0.0) {
                    continue;
                }
                const glm::dvec3 center = to_jet(frame.direction_to_display(jet_feature_position(p.astrometry, f, year)));
                const glm::dvec3 eye = cam - center;
                const double range = glm::length(eye);
                const double radius = std::hypot(k.feature_radius_m, 2.5 * min_width * range);
                const double gb = jet_gamma_beta(p, center.z);
                const double gamma = std::hypot(1.0, gb);
                const double cos_view = range > 0.0 ? glm::dot(eye, outer_dir) / range : 0.0;
                const double beaming = (gamma - gb * std::cos(theta_earth)) / (gamma - gb * cos_view);
                const double flux = f.flux * visibility * factor * std::pow(beaming, boost);
                // Volume profile (1 - r^2/R^2)^3 inside R, integrated in units of R.
                u.feature_centers[count] = glm::vec4(glm::vec3(center), static_cast<float>(radius));
                u.feature_light[count / 4][count % 4] = static_cast<float>(315.0 * flux / (64.0 * kPi * radius * radius));
                min_z = std::min(min_z, center.z - radius);
                max_z = std::max(max_z, center.z + radius);
                bound_radius = std::max(bound_radius, std::hypot(center.x, center.y) + radius);
                ++count;
            }
        }
        u.feature_bounds = glm::vec4(min_z, max_z, bound_radius * bound_radius, count);
        return gain > 0.0;
    }
    return false;
}

void SceneRenderer::draw_neutron_star(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const Simulation& sim,
                                     const CameraView& view, int index, float blend, float star_brightness)
{
    const Scene& scene = sim.scene();
    const Body& body = scene.bodies[static_cast<size_t>(index)];
    const glm::dvec3 offset = view.position - body.world_position;
    const double distance = glm::length(offset);
    const double radius = body.equatorial_radius_km;
    const double mass = body.body_gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
    const SchwarzschildStarLight light{mass * blend, radius, distance};
    const double limb = light.limb_angle();
    const float sy = 1.0f / view.focal_y;
    const float sx = sy * view.viewport.x / view.viewport.y;
    const float pixel_angle = 2.0f * sy / view.viewport.y;

    NeutronStarUniforms u{};
    u.right = glm::vec4(sx * glm::vec3(view.view[0][0], view.view[1][0], view.view[2][0]), 0.0f);
    u.up = glm::vec4(sy * glm::vec3(view.view[0][1], view.view[1][1], view.view[2][1]), 0.0f);
    u.forward = glm::vec4(-view.view[0][2], -view.view[1][2], -view.view[2][2], 0.0f);
    u.to_sky = glm::mat4(glm::mat3(scene.current_transform().axes));
    u.observer = glm::vec4(glm::vec3(offset / distance), static_cast<float>(distance / radius));
    u.geometry = glm::vec4(static_cast<float>(limb), static_cast<float>(view.proj[3][2] / radius),
                           static_cast<float>(std::sin(limb)), 4.0f * sx * sy / (view.viewport.x * view.viewport.y));
    const float surface_gain = std::lerp(kStarSurface, 1.0f, blend); // exposure for the close view
    u.surface = glm::vec4(glm::vec3(blackbody_linear_srgb(body.temperature_k)) * surface_gain, blend);
    glm::dvec3 beams[2];
    if (pulsar_beams(scene, body, sim.clock().t_tdb, sim.animation_time(), beams)) {
        u.hot_spot = glm::vec4(glm::vec3(beams[0]), blend);
    } else {
        u.hot_spot = glm::vec4(0.0f);
    }
    u.stars = glm::vec4(static_cast<float>(StarfieldPass::kSkyGrid), star_brightness,
                        m_starfield.milky_way() ? m_starfield.milky_way_brightness() : 0.0f,
                        static_cast<float>(sim.sky_visibility()));
    u.sky_params = glm::vec4(0.5f * m_starfield.max_star_size(), kMaxStarMagnification, pixel_angle, 0.0f);
    const double sky_range = std::log(kPi / limb);
    for (int i = 0; i < NeutronStarUniforms::kSamples; ++i) {
        const double s = static_cast<double>(i) / (NeutronStarUniforms::kSamples - 1);
        const double angle = limb * std::exp(sky_range * s * s);
        u.bending[static_cast<size_t>(i)] = glm::vec4(static_cast<float>(light.surface_angle(s)),
                                                    static_cast<float>(light.sky_deflection(angle)), 0.0f, 0.0f);
    }
    m_black_hole.draw_neutron_star(cmd, pass, u);
}

void SceneRenderer::release_body_textures()
{
    for (auto* textures : {&m_body_textures, &m_ring_textures, &m_night_textures, &m_relief_textures, &m_cloud_textures, &m_aurora_textures,
                           &m_field_map_textures, &m_deep_field_map_textures, &m_crust_field_map_textures}) {
        for (SDL_GPUTexture* texture : *textures) {
            if (texture) {
                SDL_ReleaseGPUTexture(m_device->device(), texture);
            }
        }
        textures->clear();
    }
}

namespace {

// A body drawn as one of its images bent around a black hole: moved to where the
// image is, turned to show the side the light leaves from (with its lighting) and
// stretched to the image's shape. Shadows from other bodies are left out.
BodyDrawItem lensed_item(const BodyDrawItem& item, const LensedView& image)
{
    BodyDrawItem out = item;
    glm::mat4 local = item.model;
    local[3] = glm::vec4(0.0f, 0.0f, 0.0f, 1.0f);
    const glm::mat3 turn(image.turn);
    out.model = glm::translate(glm::mat4(1.0f), glm::vec3(image.offset)) * glm::mat4(glm::mat3(image.stretch)) *
                glm::mat4(turn) * local;
    out.rotation = glm::mat4(turn) * item.rotation;
    out.sun_direction = turn * item.sun_direction;
    out.light2_direction = turn * item.light2_direction;
    out.ring_center = glm::vec3(image.offset);
    out.ring_normal = turn * item.ring_normal;
    out.occluder_count = 0;
    return out;
}

} // namespace

void SceneRenderer::build_body_items(const Simulation& sim, const OutputView& output_view, const ViewOptions& options,
                                     int neutron_star)
{
    const Scene& scene = sim.scene();
    const CameraView& view = output_view.camera;
    m_body_items.clear();
    m_ring_items.clear();
    m_atmosphere_items.clear();
    m_aurora_items.clear();
    const int event = scene.active_event();
    const SceneEvent* event_settings = event >= 0 ? &scene.events[static_cast<size_t>(event)] : nullptr;
    const bool ultraviolet = options.aurora_view == 2 ||
        (options.aurora_view == 0 && event_settings && event_settings->aurora_ultraviolet);
    const bool infrared = options.aurora_view == 2 ||
        (options.aurora_view == 0 && event_settings && event_settings->aurora_infrared);
    const bool visible_aurora = options.aurora_view == 1 || ultraviolet || infrared ||
        (options.aurora_view == 0 && event_settings && event_settings->aurora_visible);
    m_atmosphere_optics.resize(scene.bodies.size());
    m_plume_items.clear();
    m_impact_scars.clear();
    m_impact_plumes.clear();
    const glm::dvec3& cam = view.position;
    const int star = scene.star_index();
    const double sun_radius = star >= 0 ? scene.bodies[static_cast<size_t>(star)].equatorial_radius_km : kSunRadiusKm;

    // Bodies that can cast shadows.
    std::vector<int> casters;
    for (size_t k = 0; k < scene.bodies.size(); ++k) {
        const Body& b = scene.bodies[k];
        if (b.visible && b.kind == BodyKind::Planet) {
            casters.push_back(static_cast<int>(k));
        }
    }

    // Relative star surfaces: radiance at 550 nm over the hottest star's (a
    // pulsating star's hottest over its cycle, so that its surface brightens
    // and dims).
    double hottest_surface = 0.0;
    if (scene.view.relative_star_surfaces) {
        for (const Body& b : scene.bodies) {
            if (b.kind == BodyKind::Star) {
                const double t = b.accretion_disk ? b.accretion_disk->rim_temperature_k
                                : b.pulsation ? b.pulsation->max_temperature_k() : b.temperature_k;
                hottest_surface = std::max(hottest_surface, planck_shape(t, kStarSurfaceWavelengthNm));
            }
        }
    }

    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& body = scene.bodies[i];
        const bool drawable = body.kind == BodyKind::Planet || body.kind == BodyKind::Star ||
                              body.kind == BodyKind::BlackHole || (body.kind == BodyKind::Spacecraft && body.shape);
        if (!body.visible || !drawable || static_cast<int>(i) == neutron_star) {
            continue;
        }
        // An atmosphere with an opaque deck shows the deck (in the body's
        // color) instead of the surface.
        const Atmosphere& atmosphere = body.atmosphere;
        // Bent around a black hole: drawn at its images, without the effects around it.
        const BodyLens* lens = i < output_view.lens.size() && output_view.lens[i].lensed ? &output_view.lens[i] : nullptr;
        auto emit = [&](const BodyDrawItem& drawn) {
            if (!lens) {
                m_body_items.push_back(drawn);
                return;
            }
            for (int k = 0; k < 2; ++k) {
                if (lens->found & (1 << k)) {
                    m_body_items.push_back(lensed_item(drawn, lens->images[k]));
                }
            }
        };
        const bool show_atmosphere = options.atmospheres && atmosphere.enabled && !lens;
        const double deck_km = show_atmosphere ? atmosphere.deck_altitude_km : 0.0;
        const glm::dvec3 radii_km = glm::dvec3(body.equatorial_radius_km, body.equatorial_radius_b_km,
                                               body.polar_radius_km) + deck_km;
        const glm::vec3 radii(radii_km);

        BodyDrawItem item;
        if (i < m_body_textures.size() && m_body_textures[i] && deck_km <= 0.0) {
            // East longitude of the map's left edge (a west-positive map is mirrored via flip_u).
            item.texture = m_body_textures[i];
            item.flip_u = body.texture_west_positive;
            item.texture_left_lon_deg = static_cast<float>(body.texture_west_positive ? -body.texture_left_lon_deg
                                                                                       : body.texture_left_lon_deg);
        }
        // A shape model is in km already; the ellipsoid is a scaled unit sphere.
        item.mesh = i < m_body_meshes.size() ? m_body_meshes[i] : -1;
        if (i < m_shape_after_meshes.size() && m_shape_after_meshes[i] >= 0 &&
            sim.clock().t_tdb >= body.shape_after.t_tdb) {
            item.mesh = m_shape_after_meshes[i];
        }
        const glm::vec3 scale = item.mesh >= 0 ? glm::vec3(1.0f) : radii;
        glm::dmat3 mesh_orientation = body.orientation;
        if (item.mesh >= 0 && body.rotor.period_s > 0.0 && !body.rotor.shape) {
            mesh_orientation *= rotation_z(kTwoPi * sim.rotor_turns(static_cast<int>(i)));
        }
        item.rotation = glm::mat4(glm::mat3(mesh_orientation));
        item.model = glm::translate(glm::mat4(1.0f), to_render(body.world_position, cam)) * item.rotation *
                     glm::scale(glm::mat4(1.0f), scale);
        item.inv_scale = 1.0f / scale;
        item.atlas = item.mesh >= 0 && !body.shape->map_v.empty();
        item.fill_light = static_cast<float>(body.fill_light);
        item.color = body.color;
        item.style = static_cast<int>(body.style);
        item.surface_gain = static_cast<float>(aurora_surface_gain(body.aurora.model, infrared));
        if (body.kind == BodyKind::Star) {
            const AccretionDisk* disk = body.accretion_disk.get();
            const AccretionDisk* fed_disk = disk_fed_by(scene, body);
            if (disk && disk->illustrative_torus) {
                item.style = kStyleStar;
                item.color = glm::vec3(blackbody_linear_srgb(body.temperature_k)) * 4.0f;
                emit(item);
                continue;
            }
            const double temperature = disk ? disk->rim_temperature_k : body.temperature_k;
            item.style = disk ? kStyleAccretionDisk : kStyleStar;
            if (fed_disk && fed_disk->illustrative_torus) {
                item.style = kStyleAccretionDonor;
            }
            float radiance_scale = kStarSurface;
            if (hottest_surface > 0.0) {
                radiance_scale *= kRelativeStarSurfaceScale *
                                 static_cast<float>(planck_shape(temperature, kStarSurfaceWavelengthNm) / hottest_surface);
            }
            item.color = glm::vec3(blackbody_linear_srgb(temperature)) * radiance_scale;
            if (disk) {
                const glm::vec3 white_point(blackbody_linear_srgb(10000.0));
                item.color /= white_point;
                item.accretion = glm::vec4(glm::vec3(blackbody_linear_srgb(disk->inner_temperature_k)) *
                                              radiance_scale / white_point,
                                          static_cast<float>(1.0 / disk->outer_radius_km));
                item.accretion_turns = accretion_turns(sim.animation_time());
            }
            item.color *= static_cast<float>(observed_star_display_gain(
                scene.observed_light_curve, static_cast<int>(i), sim.clock().t_tdb));
            if (body.starspots.enabled()) {
                const float surface_scale = static_cast<float>(body.starspots.surface_scale);
                item.color *= surface_scale;
                if (const StarSpotEpoch* epoch = body.starspots.at(sim.clock().t_tdb)) {
                    const double spot_k = body.temperature_k * body.starspots.temperature_ratio;
                    item.spot_color = glm::vec3(blackbody_linear_srgb(spot_k)) * kStarSurface * surface_scale *
                                      static_cast<float>(planck_shape(spot_k, kStarSurfaceWavelengthNm) /
                                                         planck_shape(body.temperature_k, kStarSurfaceWavelengthNm));
                    item.spot_count = static_cast<int>(epoch->spots.size());
                    for (int k = 0; k < item.spot_count; ++k) {
                        const StarSpot& spot = epoch->spots[static_cast<size_t>(k)];
                        item.spots[k] = glm::vec4(glm::vec3(spot.direction), static_cast<float>(spot.radius_rad));
                    }
                }
            }
            if (!body.flares.empty()) {
                const double t = sim.clock().t_tdb;
                item.color *= static_cast<float>(body_flare_surface_scale(body, t));
                if (const StarFlare* flare = strongest_flare(body, t)) {
                    const double radius = star_flare_radius_rad(*flare, star_flare_factor(*flare, t));
                    const glm::dvec3 site = glm::transpose(scene.body_to_icrf(body, t)) *
                                            star_flare_site(scene, static_cast<int>(i), *flare, t);
                    item.flare = glm::vec4(glm::vec3(site), static_cast<float>(radius));
                    item.flare_color = glm::vec3(blackbody_linear_srgb(flare->temperature_k)) * kFlareSurface;
                }
            }
            item.texture = nullptr;
            emit(item);
            continue;
        }
        if (!body.dark_spots.empty()) {
            item.spot_count = 0;
            for (const DarkSpot& spot : body.dark_spots) {
                const DarkSpotState state = dark_spot_state(spot, body.equatorial_radius_km, sim.clock().t_tdb);
                if (state.contrast != glm::dvec3(0.0) && item.spot_count < kMaxDarkSpots) {
                    item.spots[item.spot_count] = glm::vec4(static_cast<float>(state.east_lon_rad), static_cast<float>(state.lat_rad),
                                                            static_cast<float>(state.width_ew_rad), static_cast<float>(state.width_ns_rad));
                    item.spot_tints[item.spot_count] = glm::vec4(glm::vec3(state.contrast), 0.0f);
                    ++item.spot_count;
                }
            }
        }
        if (body.kind == BodyKind::BlackHole) {
            if (m_black_hole.ready()) {
                continue; // ray traced (shadow, lensing, disk) by trace_black_hole()
            }
            item.style = kStyleBlackHole;
            item.texture = nullptr;
            m_body_items.push_back(item);
            continue;
        }

        // Bodies orbiting a black hole with an accretion disk are lit by the disk,
        // which outshines the scene's stars there; the rest by the brightest
        // star where they are (e.g. Proxima for its planets in the alpha Cen
        // scene) and a second one if it adds light (the other sun of a
        // circumbinary planet), or else by the sun.
        glm::dvec3 light = scene.sun_position();
        double light_radius = sun_radius;
        const Body* parent = body.parent >= 0 ? &scene.bodies[static_cast<size_t>(body.parent)] : nullptr;
        StarLight stars[kMaxStarLights];
        int star_count = 0;
        if (parent && parent->kind == BodyKind::BlackHole && (parent->disk_outer_m > 0.0 || parent->hot_flow)) {
            light = parent->world_position;
            light_radius = (parent->hot_flow ? kHotFlowLightRadiusM : parent->disk_outer_m) * parent->gm_km3_s2 /
                           (kSpeedOfLightKmS * kSpeedOfLightKmS);
        } else if (star_count = scene.lighting_stars(static_cast<int>(i), stars, kMaxStarLights); star_count > 0) {
            const Body& brightest = scene.bodies[static_cast<size_t>(stars[0].star)];
            light = brightest.world_position;
            light_radius = brightest.equatorial_radius_km;
        }
        const glm::dvec3 to_sun = light - body.world_position;
        const double sun_distance = glm::length(to_sun);
        item.sun_direction = glm::vec3(to_sun / sun_distance);
        item.sun_angular_radius = static_cast<float>(light_radius / sun_distance);
        if (star_count > 1) {
            // Colors relative to the brightest star, which looks white (the eye
            // adapts to it); the luminance follows the bolometric flux.
            const Body& first = scene.bodies[static_cast<size_t>(stars[0].star)];
            const Body& second = scene.bodies[static_cast<size_t>(stars[1].star)];
            const glm::dvec3 to_second = second.world_position - body.world_position;
            const double second_distance = glm::length(to_second);
            const glm::dvec3 tint = blackbody_linear_srgb(second.temperature_k) /
                                     glm::max(blackbody_linear_srgb(first.temperature_k), glm::dvec3(1e-3));
            const double luminance = glm::dot(tint, glm::dvec3(0.2126, 0.7152, 0.0722));
            item.light2_direction = glm::vec3(to_second / second_distance);
            item.light2_angular_radius = static_cast<float>(second.equatorial_radius_km / second_distance);
            item.light2_color = glm::vec3(tint * (stars[1].relative_flux / luminance));
        }

        if (show_atmosphere && item.surface_gain == 1.0f) {
            // In units of the base radius (the shell's unit sphere).
            const double base_km = radii_km.x;
            AtmosphereOptics& optics = m_atmosphere_optics[i];
            optics.rayleigh_depth = glm::vec3(atmosphere.rayleigh_depth);
            optics.rayleigh_scale_height = static_cast<float>(atmosphere.rayleigh_scale_height_km / base_km);
            optics.haze_attenuation =
                glm::vec3(atmosphere.haze_depth * (1.0 - atmosphere.haze_albedo * atmosphere.haze_g));
            optics.haze_scale_height = static_cast<float>(atmosphere.haze_scale_height_km / base_km);
            optics.haze_scattering = glm::vec3(atmosphere.haze_depth * atmosphere.haze_albedo);
            optics.haze_g = static_cast<float>(atmosphere.haze_g);
            item.atmosphere = &optics;

            const glm::dmat3 linear = body.orientation * glm::dmat3(glm::dvec3(radii_km.x, 0.0, 0.0),
                                                                    glm::dvec3(0.0, radii_km.y, 0.0),
                                                                    glm::dvec3(0.0, 0.0, radii_km.z));
            const glm::dmat3 to_unit = glm::inverse(linear);
            AtmosphereDrawItem shell;
            shell.model = glm::translate(glm::mat4(1.0f), to_render(body.world_position, cam)) *
                          glm::mat4(glm::mat3(linear));
            shell.to_unit = glm::mat3(to_unit);
            shell.camera_unit = glm::vec3(to_unit * (cam - body.world_position));
            shell.top = static_cast<float>(1.0 + atmosphere.height_km / base_km);
            shell.sun_direction = item.sun_direction;
            shell.sun_angular_radius = item.sun_angular_radius;
            shell.optics = optics;
            shell.gain = static_cast<float>(atmosphere.gain);
            shell.refraction = atmosphere.refraction.get();
            shell.refracted_sun_color = glm::vec3(blackbody_linear_srgb(5772.0)) *
                (kStarSurface * static_cast<float>(atmosphere.refraction_gain));
            shell.inverse_sun_distance = static_cast<float>(base_km / glm::length(scene.sun_position() - body.world_position));
            m_atmosphere_items.push_back(shell);
        }
        // Earth's aurora goes with the atmospheres.
        if (aurora_shown(body.aurora.model, visible_aurora, ultraviolet, infrared) && !lens &&
            (body.aurora.model != AuroraModel::Earth || show_atmosphere)) {
            add_aurora_items(sim, output_view, i, item, ultraviolet);
        }
        if (i < m_night_textures.size() && m_night_textures[i] && item.texture) {
            item.night_lights = m_night_textures[i];
            item.night_lights_color = body.night_lights.color;
            item.night_lights_gain = static_cast<float>(body.night_lights.gain);
        }
        // The clouds go with the atmospheres.
        if (i < m_cloud_textures.size() && m_cloud_textures[i] && item.texture && show_atmosphere) {
            item.clouds = m_cloud_textures[i];
            item.cloud_albedo = static_cast<float>(body.clouds.albedo);
            item.cloud_flow = glm::vec4(static_cast<float>(sim.cloud_phase()), static_cast<float>(kCloudCycleDays),
                                        static_cast<float>(body.clouds.tropical_drift_deg_per_day),
                                        static_cast<float>(body.clouds.midlatitude_drift_deg_per_day));
        }
        if (i < m_relief_textures.size() && m_relief_textures[i] && item.texture) {
            item.relief = m_relief_textures[i];
            item.relief_slope = static_cast<float>(kReliefMaxSlope * body.relief.exaggeration);
            if (body.sea.wind_m_s >= 0.0) {
                item.sea_slope_variance = static_cast<float>(sea_slope_variance(body.sea.wind_m_s));
                item.sea_reflectance = static_cast<float>(fresnel_normal_reflectance(body.sea.refractive_index));
            }
        }
        // The deep or crustal map where the view asks for it and the body has one, else the surface's.
        const FieldMapView map_view = options.magnetic_map_view == 3   ? FieldMapView::None
                                      : options.magnetic_map_view == 4 ? FieldMapView::Crust
                                      : options.magnetic_map_view == 2 ? FieldMapView::Deep
                                      : options.magnetic_map_view == 1 ? FieldMapView::Surface
                                      : event_settings                 ? event_settings->magnetic_map
                                                                       : FieldMapView::None;
        if (map_view != FieldMapView::None && i < m_field_map_textures.size()) {
            // A field that changes over the years has a new map (Scene::update).
            if (body.magnetic_field.series && body.magnetic_map.surface && m_field_map_years[i] != body.magnetic_field.model_year) {
                if (m_field_map_textures[i]) {
                    SDL_ReleaseGPUTexture(m_device->device(), m_field_map_textures[i]);
                }
                const FieldMap& map = *body.magnetic_map.surface;
                const auto pixels = map.texture_rgba();
                m_field_map_textures[i] = create_texture_rgba8(m_device->device(), pixels.data(), static_cast<uint32_t>(map.width),
                                                               static_cast<uint32_t>(map.height), false, true);
                m_field_map_years[i] = body.magnetic_field.model_year;
            }
            SDL_GPUTexture* other = map_view == FieldMapView::Deep    ? m_deep_field_map_textures[i]
                                    : map_view == FieldMapView::Crust ? m_crust_field_map_textures[i]
                                                                      : nullptr;
            item.field_map = other ? other : m_field_map_textures[i];
            const FieldMap* shown = !other                            ? body.magnetic_map.surface.get()
                                    : map_view == FieldMapView::Deep ? body.magnetic_map.deep.get()
                                                                      : body.magnetic_map.crust.get();
            item.field_map_strength = shown && shown->magnitude;
            // The map's column 0 is 180 W of its own zero, which may turn against the body's.
            const double u = (item.texture_left_lon_deg + 180.0 - magnetic_map_turn_deg(body, sim.clock().t_tdb)) / 360.0;
            item.field_map_u = static_cast<float>(u - std::floor(u));
        }

        SDL_GPUTexture* ring_texture = i < m_ring_textures.size() && !lens ? m_ring_textures[i] : nullptr;
        if (ring_texture) {
            // The rings shade the planet...
            item.ring_profile = ring_texture;
            item.ring_center = to_render(body.world_position, cam);
            item.ring_normal = glm::vec3(body.orientation[2]);
            item.ring_inner_km = static_cast<float>(body.rings.inner_km);
            item.ring_outer_km = static_cast<float>(body.rings.outer_km);
            item.ring_samples = static_cast<float>(body.rings.profile.size());

            // ...and are drawn in the body-fixed frame, where their plane is the equator.
            const glm::dmat3 to_body = glm::transpose(body.orientation);
            RingDrawItem ring;
            ring.model = glm::translate(glm::mat4(1.0f), to_render(body.world_position, cam)) *
                         glm::mat4(glm::mat3(body.orientation));
            ring.sun_direction = glm::vec3(to_body * (to_sun / sun_distance));
            ring.sun_angular_radius = item.sun_angular_radius;
            ring.camera = glm::vec3(to_body * (cam - body.world_position));
            ring.color = body.rings.color;
            ring.gain = static_cast<float>(body.rings.gain);
            ring.phase_g = static_cast<float>(body.rings.phase_g);
            ring.equatorial_radius = static_cast<float>(body.equatorial_radius_km);
            ring.polar_radius = static_cast<float>(body.polar_radius_km);
            ring.inner_km = static_cast<float>(body.rings.inner_km);
            ring.outer_km = static_cast<float>(body.rings.outer_km);
            ring.mesh_inner_km = ring.inner_km;
            ring.mesh_outer_km = ring.outer_km;
            ring.profile = ring_texture;
            if (body.rings.shaped()) {
                set_ring_bands(body, scene.current_transform().axes * body.orientation, scene.time(),
                               to_body * (cam - body.world_position), ring);
            }
            m_ring_items.push_back(ring);
        }

        // The nearest other bodies are the only plausible shadow casters.
        std::sort(casters.begin(), casters.end(), [&](int a, int b) {
            return glm::length(scene.bodies[static_cast<size_t>(a)].world_position - body.world_position) <
                   glm::length(scene.bodies[static_cast<size_t>(b)].world_position - body.world_position);
        });
        for (int k : casters) {
            if (k == static_cast<int>(i) || item.occluder_count >= kMaxOccluders) {
                continue;
            }
            const Body& other = scene.bodies[static_cast<size_t>(k)];
            item.occluders[item.occluder_count++] = glm::vec4(to_render(other.world_position, cam),
                                                              static_cast<float>(other.equatorial_radius_km));
        }
        if (options.plumes && !lens) {
            const glm::dvec3 sun_body = glm::transpose(body.orientation) * glm::dvec3(item.sun_direction);
            for (const Plume& plume : body.plumes) {
                add_plume_items(body, plume, cam, sun_body, item.sun_angular_radius, item.occluders,
                                item.occluder_count, m_plume_items);
            }
        }
        if (!body.impacts.empty() && !lens) {
            add_impact_items(body, sim.clock().t_tdb, std::abs(sim.clock().warp), cam,
                             glm::transpose(body.orientation) * glm::dvec3(item.sun_direction), item.sun_angular_radius,
                             0.5 * view.viewport.y * view.focal_y, options.plumes, m_impact_scars, m_impact_plumes);
        }
        emit(item);

        // The rotor: the same body turned about its z axis.
        if (const int rotor = i < m_rotor_meshes.size() ? m_rotor_meshes[i] : -1; rotor >= 0) {
            const double angle = kTwoPi * sim.rotor_turns(static_cast<int>(i));
            const glm::dmat3 turn = rotation_z(angle);
            item.mesh = rotor;
            item.rotation = glm::mat4(glm::mat3(body.orientation * turn));
            item.model = glm::translate(glm::mat4(1.0f), to_render(body.world_position, cam)) * item.rotation;
            emit(item);
        }
    }
}

void SceneRenderer::build_belt_items(const Simulation& sim, const OutputView& output_view, const ViewOptions& options)
{
    const Scene& scene = sim.scene();
    const CameraView& view = output_view.camera;
    m_belt_items.clear();
    if (!options.belts) {
        return;
    }
    // J2000 ecliptic -> ICRF (SBDB elements use the IAU 1976 obliquity, 84381.448") -> display.
    const double eps = 84381.448 / 3600.0 * kDegToRad;
    const glm::dmat3 icrf_from_ecliptic(glm::dvec3(1.0, 0.0, 0.0), glm::dvec3(0.0, std::cos(eps), std::sin(eps)),
                                        glm::dvec3(0.0, -std::sin(eps), std::cos(eps)));
    const glm::dmat3 display_from_ecliptic = glm::transpose(scene.current_transform().axes) * icrf_from_ecliptic;
    const glm::dvec3 sun = scene.sun_position() - view.position;
    const double px_per_radian = 0.5 * view.viewport.y * view.focal_y;
    for (size_t k = 0; k < scene.belts.size(); ++k) {
        if (!scene.belt_shown(k)) {
            continue;
        }
        const SceneBelt& belt = scene.belts[k];
        BeltDrawItem item;
        item.belt = k < m_belt_ids.size() ? m_belt_ids[k] : -1;
        item.sun_relative = glm::vec3(sun);
        item.display_from_ecliptic = glm::mat3(display_from_ecliptic);
        item.days_since_epoch = static_cast<float>((sim.clock().t_tdb - belt.epoch_tdb) / kSecondsPerDay);
        item.point_size_px = static_cast<float>(belt.point_size_px * output_view.content_scale);
        item.color = belt.color;
        // Once the belt shrinks below kBeltFullRadiusPx on screen, dim each point with
        // the belt's apparent area: its surface brightness stays the same instead of
        // tens of thousands of points piling up into a glare around the Sun.
        const double radius_px = k < m_belt_radius_km.size() ? m_belt_radius_km[k] / glm::length(sun) * px_per_radian : 0.0;
        const double area = std::min(1.0, radius_px / (kBeltFullRadiusPx * output_view.content_scale));
        item.brightness = static_cast<float>(belt.brightness * area * area);
        item.reference_h = k < m_belt_reference_h.size() ? m_belt_reference_h[k] : 0.0f;
        m_belt_items.push_back(item);
    }
}

void SceneRenderer::load_pinwheel(const Scene& scene)
{
    const Pinwheel& p = scene.pinwheel;
    if (!p.enabled()) {
        m_pinwheel.clear();
        return;
    }
    std::vector<PinwheelGpuGrain> gpu;
    gpu.reserve(p.grains.size());
    for (const PinwheelGrain& g : p.grains) {
        gpu.push_back({g.direction, g.turn + g.phase, g.tangent, g.weight});
    }
    m_pinwheel.set_grains(gpu.data(), static_cast<uint32_t>(gpu.size()));
    // Distances on a grid in the square root of the age: fine where the dust
    // still accelerates, near the center.
    for (int i = 0; i < kPinwheelRadiusCount; ++i) {
        const double share = static_cast<double>(i) / (kPinwheelRadiusCount - 1);
        m_pinwheel_radius[static_cast<size_t>(i)] =
            static_cast<float>(pinwheel_radius(p, share * share * p.turns * p.period_s));
    }
    if (p.emission) {
        // Gas glowing in a line: the same color everywhere, in both views.
        glm::dvec3 line = srgb_to_linear(glm::dvec3(p.emission_color));
        line /= std::max({line.r, line.g, line.b, 1e-30});
        m_pinwheel_colors.fill(glm::vec4(glm::vec3(line), 1.0f));
        m_pinwheel_visible_colors = m_pinwheel_colors;
        return;
    }
    // In visible light: the dust's own glow at its temperature and the
    // starlight it scatters (the stars' color), in proportion to their
    // light, brightness relative to the nucleation radius.
    const double star_share = pinwheel_star_visible_share(scene, p);
    glm::dvec3 star_color(0.0);
    for (int star : {p.primary, p.secondary}) {
        const Body& b = scene.bodies[static_cast<size_t>(star)];
        star_color += b.luminosity_solar * blackbody_band_share(b.temperature_k, kVisibleLoNm, kVisibleHiNm) *
                      blackbody_linear_srgb(b.temperature_k);
    }
    const PinwheelVisibleLight at_nucleation = pinwheel_visible_light(p, p.nucleation_radius_km, star_share);
    const double reference = at_nucleation.thermal + at_nucleation.scattered;

    const double r_end = pinwheel_radius(p, p.turns * p.period_s);
    for (int i = 0; i < kPinwheelColorCount; ++i) {
        const double r = p.nucleation_radius_km *
                         std::pow(r_end / p.nucleation_radius_km, static_cast<double>(i) / (kPinwheelColorCount - 1));
        const double t = pinwheel_dust_temperature(p, r);
        const glm::dvec3 infrared = blackbody_linear_srgb(kPinwheelColorShift * t);
        m_pinwheel_colors[static_cast<size_t>(i)] = glm::vec4(glm::vec3(infrared), 1.0f);

        const PinwheelVisibleLight light = pinwheel_visible_light(p, r, star_share);
        glm::dvec3 visible = light.thermal * blackbody_linear_srgb(t) + light.scattered * star_color / glm::length(star_color);
        visible /= std::max({visible.r, visible.g, visible.b, 1e-30});
        const double brightness = std::pow((light.thermal + light.scattered) / reference, p.display_gamma);
        m_pinwheel_visible_colors[static_cast<size_t>(i)] =
            glm::vec4(glm::vec3(visible), static_cast<float>(brightness));
    }
}

PinwheelDrawItem SceneRenderer::pinwheel_item(const Simulation& sim, const OutputView& output_view) const
{
    const Scene& scene = sim.scene();
    const Pinwheel& p = scene.pinwheel;
    PinwheelDrawItem item;
    item.center = to_render(scene.bodies[static_cast<size_t>(p.center)].world_position, output_view.camera.position);
    item.display_from_icrf = glm::mat3(glm::transpose(scene.current_transform().axes));
    const double cycles = (sim.clock().t_tdb - p.t_ref_tdb) / p.period_s / p.turns;
    item.cycle = static_cast<float>(cycles - std::floor(cycles));
    item.turns = static_cast<float>(p.turns);
    item.nucleation_km = static_cast<float>(p.nucleation_radius_km);
    // Grains are 2 pi sin(half angle) r / grains_per_ring apart around a ring,
    // and (the angle the axis sweeps) r / rings_per_turn from ring to ring (on
    // the orbit plane).
    const double half = 0.5 * p.opening_angle_deg * kDegToRad;
    item.sigma_along = static_cast<float>(kPinwheelPatch * kTwoPi * std::sin(half) / p.grains_per_ring);
    item.sigma_across = static_cast<float>(kPinwheelPatch * p.window_rad() / p.rings_per_turn);
    item.wall_sigma_km = static_cast<float>(p.wall_sigma_km);
    item.min_sigma_px = static_cast<float>(kPinwheelMinPx * output_view.content_scale);
    const double camera_km = glm::length(glm::dvec3(item.center));
    const double light = observed_light_factor(scene.observed_light_curve, sim.clock().t_tdb);
    item.radiance = static_cast<float>(kPinwheelRadiance * sim.pinwheel_visibility() *
                                       std::min(1.0, camera_km / (kPinwheelAdaptRadii * p.nucleation_radius_km)) *
                                       sim.pinwheel_exposure() * std::pow(light, p.display_gamma));
    if (std::isfinite(p.t_from_tdb)) {
        item.max_age = static_cast<float>(std::max((sim.clock().t_tdb - p.t_from_tdb) / p.period_s, -1.0));
    }
    item.gamma = static_cast<float>(p.display_gamma);
    item.reference_km = static_cast<float>(p.display_reference_km > 0.0 ? p.display_reference_km
                                                                        : p.nucleation_radius_km);
    item.cull_radiance = kPinwheelCullRadiance;
    const int event = scene.active_event();
    const bool visible = event >= 0 && scene.events[static_cast<size_t>(event)].dust_visible;
    item.colors = visible ? m_pinwheel_visible_colors : m_pinwheel_colors;
    item.radius = m_pinwheel_radius;
    return item;
}

void SceneRenderer::load_nebulae(const Scene& scene)
{
    m_nebula_first.clear();
    std::vector<NebulaGpuGrain> gpu;
    for (const Nebula& n : scene.nebulae) {
        m_nebula_first.push_back(static_cast<uint32_t>(gpu.size()));
        for (const NebulaGrain& g : n.grains) {
            gpu.push_back({g.position, g.weight, g.normal, 0.0f});
        }
    }
    if (gpu.empty()) {
        m_nebula.clear();
        return;
    }
    m_nebula.set_grains(gpu.data(), static_cast<uint32_t>(gpu.size()));
    NebulaThermalColors thermal;
    thermal.lo_k = kNebulaThermalLoK;
    thermal.hi_k = kNebulaThermalHiK;
    for (int i = 0; i < kNebulaThermalCount; ++i) {
        const double t = kNebulaThermalLoK *
                         std::pow(kNebulaThermalHiK / kNebulaThermalLoK, static_cast<double>(i) / (kNebulaThermalCount - 1));
        thermal.colors[static_cast<size_t>(i)] = glm::vec4(glm::vec3(blackbody_linear_srgb(kNebulaInfraredShift * t)),
                                                           static_cast<float>(nebula_infrared_emission(t)));
    }
    m_nebula.set_thermal_colors(thermal);
}

void SceneRenderer::build_nebula_items(const Simulation& sim, const OutputView& output_view)
{
    const Scene& scene = sim.scene();
    const double t = sim.clock().t_tdb;
    const int event = scene.active_event();
    const bool infrared = event >= 0 && scene.events[static_cast<size_t>(event)].nebula_infrared;
    const double event_gain = event >= 0 ? scene.events[static_cast<size_t>(event)].nebula_display_gain : 1.0;
    // What the stars light follows their observed brightness, compressed like the rest.
    const double light = observed_light_factor(scene.observed_light_curve, t);
    m_nebula_items.clear();
    if (event >= 0 && (scene.events[static_cast<size_t>(event)].disk_gas ||
                       scene.events[static_cast<size_t>(event)].disk_millimeter)) {
        return;
    }
    for (size_t k = 0; k < scene.nebulae.size(); ++k) {
        const Nebula& n = scene.nebulae[k];
        const double scale = nebula_scale(n, t);
        if (!n.enabled() || scale <= 0.0 || (infrared && n.infrared.empty()) || (!infrared && n.infrared_only)) {
            continue;
        }
        NebulaDrawItem item;
        item.first = m_nebula_first[k];
        item.count = static_cast<uint32_t>(n.grains.size());
        item.light = n.light == NebulaLight::Emission ? NebulaDrawLight::Emission : NebulaDrawLight::Scattered;
        item.center =
            to_render(scene.bodies[static_cast<size_t>(n.center)].world_position, output_view.camera.position);
        item.display_from_icrf = glm::mat3(glm::transpose(scene.current_transform().axes));
        item.scale = static_cast<float>(scale);
        item.patch_sigma_km = static_cast<float>(n.patch_sigma_km);
        item.wall_sigma_km = static_cast<float>(n.wall_sigma_km);
        item.min_sigma_px = static_cast<float>(kNebulaMinPx * output_view.content_scale);
        item.asymmetry_g = static_cast<float>(n.asymmetry_g);
        item.reference_km = static_cast<float>(n.display_reference_km);
        const double camera_km = glm::length(glm::dvec3(item.center));
        const double adapt_km = kNebulaAdaptShare * nebula_extent_km(n, t);
        item.radiance = static_cast<float>(kNebulaRadiance * event_gain * nebula_exposure(n, t) *
                                           std::pow(light, n.display_gamma) *
                                           (adapt_km > 0.0 ? std::min(1.0, camera_km / adapt_km) : 1.0));
        item.gamma = static_cast<float>(n.display_gamma);
        item.cull_radiance = kNebulaCullRadiance;
        item.color = n.color;
        if (!infrared) {
            item.radiance *= static_cast<float>(n.visible_display_gain);
            item.cull_radiance *= static_cast<float>(std::min(1.0, n.visible_display_gain));
            m_nebula_items.push_back(item);
            continue;
        }
        // Layer by layer, brightness relative to the first layer's grains at the
        // reference distance.
        const NebulaLayer& first = n.infrared.front();
        const double reference_emission =
            nebula_infrared_emission(nebula_dust_temperature(n, first, n.display_reference_km));
        for (const NebulaLayer& layer : n.infrared) {
            NebulaDrawItem l = item;
            l.light = NebulaDrawLight::Thermal;
            l.radius_share = static_cast<float>(layer.radius_share);
            l.wall_sigma_km = static_cast<float>(layer.wall_sigma_km);
            l.column = static_cast<float>(layer.column / reference_emission);
            l.temperature_k = static_cast<float>(layer.temperature_k);
            l.temperature_km = static_cast<float>(layer.radius_share * n.mean_distance_km);
            l.temperature_index = static_cast<float>(n.temperature_index);
            m_nebula_items.push_back(l);
        }
    }
}

void SceneRenderer::build_comet_items(const Simulation& sim, const OutputView& output_view, const ViewOptions& options)
{
    const Scene& scene = sim.scene();
    const CameraView& view = output_view.camera;
    m_comet_items.clear();
    std::vector<DustSplat>& splats = m_dust.splats();
    splats.clear();
    if (!options.comets) {
        return;
    }
    const glm::dvec3& cam = view.position;
    const double px_per_radian = 0.5 * view.viewport.y * view.focal_y;
    const FrameTransform& transform = scene.current_transform();
    const State sun = scene.sun_icrf_state_at(sim.clock().t_tdb);
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& body = scene.bodies[i];
        const Body::Comet& comet = body.comet;
        if (!comet.enabled || !body.visible) {
            continue;
        }
        const State state = scene.icrf_state_at(static_cast<int>(i), sim.clock().t_tdb);
        const glm::dvec3 helio = state.position - sun.position;
        const double r_au = glm::length(helio) / kAuKm;
        const glm::dvec3 tail_axis = glm::normalize(
            transform.direction_to_display(ion_tail_direction(helio, state.velocity - sun.velocity, comet.solar_wind_km_s)));

        // Local frame: x along the tail.
        const glm::dvec3 helper = std::abs(tail_axis.z) < 0.9 ? glm::dvec3(0.0, 0.0, 1.0) : glm::dvec3(1.0, 0.0, 0.0);
        const glm::dvec3 y = glm::normalize(glm::cross(helper, tail_axis));
        const glm::dmat3 rot(tail_axis, y, glm::cross(tail_axis, y)); // local -> display
        const glm::dmat3 to_local = glm::transpose(rot);
        const glm::dvec3 rel = cam - body.world_position;
        const double distance = glm::length(rel);

        // Dust coma: grains ejected sunward at v0 sqrt(beta / r_h) turn back at
        // v^2 / (2 beta g) = v0^2 r_h au^2 / (2 GM), whatever beta (fountain model).
        const double v0 = comet.dust_speed_km_s;
        const double dust_turn = v0 * v0 * r_au * kAuKm * kAuKm / (2.0 * scene.sun_gm());

        // Scale lengths grow as r_h^2 (comet.hpp). A comet of dust alone has no gas to scale by.
        double lp = kC2ParentScaleKm * r_au * r_au;
        double ld = comet.dust_only ? dust_turn : kC2DaughterScaleKm * r_au * r_au;
        const double widen = std::max(1.0, kComaMinPx / (ld / distance * px_per_radian));
        lp *= widen;
        ld *= widen;

        const double near_km = kComaNearScales * ld;
        const double seen_from_km = std::max(distance, near_km);
        const double magnitude =
            comet_total_magnitude(comet.m1, comet.k1, r_au) + 5.0 * std::log10(seen_from_km / kAuKm);
        const double flux = std::pow(10.0, -0.4 * kCometMagnitudeGamma * (magnitude - kCometReferenceMag));
        const double luminosity = kComaGain * flux * seen_from_km * seen_from_km;
        // Closer in, a coma's column density at a given angle from the nucleus grows as
        // 1 / distance (the density falls as 1 / r^2 inside the scale lengths) and would fill
        // the screen with white near the nucleus: dim the comae (not the tails, which are
        // extended) so that they look as they do from near_km.
        const double coma_luminosity = luminosity * std::min(1.0, distance / near_km);

        CometDrawItem base;
        base.model = glm::translate(glm::mat4(1.0f), to_render(body.world_position, cam)) * glm::mat4(glm::mat3(rot));
        base.to_local = glm::mat3(to_local);
        base.camera_local = glm::vec3(to_local * rel);
        // Rays stop at the nucleus and the bodies nearest the camera.
        const double nucleus = std::cbrt(body.equatorial_radius_km * body.equatorial_radius_b_km * body.polar_radius_km);
        base.nucleus_mesh = m_comet_meshes[i];
        base.to_nucleus = glm::mat3(glm::transpose(glm::dmat3(body.orientation)) * rot);
        if (base.nucleus_mesh < 0) {
            base.occluders[base.occluder_count++] = glm::vec4(0.0f, 0.0f, 0.0f, static_cast<float>(nucleus));
        }
        std::vector<std::pair<double, size_t>> near;
        for (size_t k = 0; k < scene.bodies.size(); ++k) {
            const Body& other = scene.bodies[k];
            // Another comet's nucleus is too small to matter, and SL9 has twenty of them.
            if (k != i && other.visible && other.kind == BodyKind::Planet && !other.comet.enabled) {
                near.emplace_back(glm::length(other.world_position - cam), k);
            }
        }
        std::sort(near.begin(), near.end());
        for (const auto& entry : near) {
            if (base.occluder_count >= kMaxCometOccluders) {
                break;
            }
            const Body& other = scene.bodies[entry.second];
            base.occluders[base.occluder_count++] =
                glm::vec4(glm::vec3(to_local * (other.world_position - body.world_position)),
                          static_cast<float>(other.equatorial_radius_km));
        }

        CometDrawItem coma = base;
        coma.type = CometDrawItem::Coma;
        coma.shape = glm::vec3(static_cast<float>(lp), static_cast<float>(ld), static_cast<float>(nucleus));
        coma.color = comet.coma_color;
        coma.brightness = static_cast<float>(coma_luminosity);
        coma.box_min = glm::vec3(static_cast<float>(-kComaReach * ld));
        coma.box_max = glm::vec3(static_cast<float>(kComaReach * ld));
        if (!comet.dust_only) {
            m_comet_items.push_back(coma);
        }

        const double length = comet.ion_tail_length_km;
        const double tail_area = 0.5 * comet.ion_tail_diameter_km * length / (ld * ld / (widen * widen));
        const double tail_share = kIonTailShare * std::pow(tail_area, 1.0 - kCometMagnitudeGamma);
        const double w0 = std::max(0.5 * comet.ion_tail_diameter_km, kIonTailMinPx * distance / px_per_radian);
        const double reach = kIonTailReach * length;
        const double end_width = 3.0 * (w0 + reach * kIonTailOpening);
        CometDrawItem tail = base;
        tail.type = CometDrawItem::IonTail;
        tail.shape = glm::vec3(static_cast<float>(w0), static_cast<float>(kIonTailOpening), static_cast<float>(length));
        tail.color = comet.ion_tail_color;
        tail.brightness = static_cast<float>(tail_share * luminosity);
        tail.box_min = glm::vec3(static_cast<float>(-2.0 * w0), static_cast<float>(-end_width), static_cast<float>(-end_width));
        tail.box_max = glm::vec3(static_cast<float>(reach), static_cast<float>(end_width), static_cast<float>(end_width));
        if (!comet.dust_only) {
            m_comet_items.push_back(tail);
        }

        const double dust_scale = std::max(dust_turn, kComaMinPx * distance / px_per_radian);
        const glm::dvec3 sun_display = scene.sun_position();
        const double cos_nucleus =
            glm::dot(glm::normalize(body.world_position - sun_display), glm::normalize(cam - body.world_position));
        CometDrawItem dust_coma = base;
        dust_coma.type = CometDrawItem::Coma;
        dust_coma.shape = glm::vec3(static_cast<float>(1e-3 * dust_scale), static_cast<float>(dust_scale),
                                    static_cast<float>(nucleus));
        dust_coma.color = comet.dust_color;
        dust_coma.brightness = static_cast<float>((comet.dust_only ? 1.0 : kDustComaShare) * coma_luminosity *
                                                  dust_phase(cos_nucleus));
        dust_coma.box_min = glm::vec3(static_cast<float>(-kComaReach * dust_scale));
        dust_coma.box_max = glm::vec3(static_cast<float>(kComaReach * dust_scale));
        m_comet_items.push_back(dust_coma);
        if (comet.dust_only && !comet.bound_tail) {
            continue;
        }

        // Dust tail: Finson-Probstein grains, or those released once and orbiting the planet (comet.hpp).
        const std::vector<DustGrain>* tail_grains = nullptr;
        if (comet.bound_tail) {
            m_bound_tails[i].update(scene, static_cast<int>(i), sim.clock().t_tdb);
            tail_grains = &m_bound_tails[i].grains();
        } else {
            m_dust_tails[i].update(scene, static_cast<int>(i), sim.clock().t_tdb);
            tail_grains = &m_dust_tails[i].grains();
        }
        const double ld_physical = ld / widen;
        const double tail_luminosity = (comet.bound_tail ? kBoundTailShare : kDustTailShare) * luminosity;
        for (const DustGrain& g : *tail_grains) {
            const glm::dvec3 d = g.position - state.position;
            const double boost =
                std::pow(std::max(glm::dot(d, d) / (ld_physical * ld_physical), 1.0), 1.0 - kCometMagnitudeGamma);
            const glm::dvec3 world = transform.to_display(g.position);
            const double cos_angle = glm::dot(glm::normalize(world - sun_display), glm::normalize(cam - world));
            const double sigma = dust_scale + kDustSpread * g.ejection_km_s * g.age_s;
            const double sigma_px = sigma / glm::length(world - cam) * px_per_radian;
            if (sigma_px >= kDustMaxPx) {
                continue;
            }
            const double keep = std::min(1.0, kDustThinPx * kDustThinPx / (sigma_px * sigma_px));
            if (g.random >= keep) {
                continue;
            }
            const double near_fade =
                (1.0 - std::clamp((sigma_px - kDustFadePx) / (kDustMaxPx - kDustFadePx), 0.0, 1.0)) / keep;
            DustSplat splat;
            splat.position = to_render(world, cam);
            splat.sigma_km = static_cast<float>(sigma);
            splat.color = comet.dust_color;
            splat.luminosity =
                static_cast<float>(tail_luminosity * boost * near_fade * g.weight * dust_phase(cos_angle));
            splats.push_back(splat);
        }
    }
}

// Unresolved, sunlit rocks share the depth-tested Gaussian pass with comet
// grains. The mapping view adds a trail in the current primary-centered
// frame, not a streak caused by the motion of the spacecraft.
float SceneRenderer::add_boulders(const Simulation& sim, const CameraView& view)
{
    const Scene& scene = sim.scene();
    const BoulderSwarm& swarm = scene.boulders;
    const double now = sim.clock().t_tdb;
    if (!swarm.covers(now)) return 0.0f;
    const Body& primary = scene.bodies[static_cast<size_t>(swarm.primary)];
    if (!primary.visible) return 0.0f;

    const int event = scene.active_event();
    const glm::dvec3 center = primary.world_position - view.position;
    const glm::dvec3 sun = glm::normalize(scene.sun_position() - primary.world_position);
    const double px_per_radian = 0.5 * view.viewport.y * view.focal_y;
    const FrameTransform& frame = scene.current_transform();
    auto& splats = m_dust.splats();
    // Fade the overlay and background suppression together at the ends
    // of the data and when zoomed too far out to separate the points.
    double gain = 0.0;
    if (event >= 0 && scene.events[static_cast<size_t>(event)].boulders_enhanced) {
        const auto& arc = swarm.tracks.front().motion;
        const double edge = std::min(now - arc.start(), arc.end() - now);
        const double primary_px = primary.equatorial_radius_km * px_per_radian / std::max(glm::length(center), 1e-9);
        gain = glm::smoothstep(0.0, 600.0, edge) * glm::smoothstep(2.0, 12.0, primary_px);
    }
    constexpr int kHistory = 24;
    for (const auto& track : swarm.tracks) {
        const double radius = 0.0005 * track.diameter_m;
        for (int i = 0; i <= (gain > 0.0 ? kHistory : 0); ++i) {
            const double t = now - i * (1200.0 / kHistory);
            if (t < track.motion.start()) break;
            const glm::dvec3 p = frame.direction_to_display(track.motion.eval(t).position);
            // Parallel sunlight, spherical primary. The depth buffer handles
            // occultations by either mesh from the viewer's direction.
            if (glm::dot(p, sun) < 0.0 && glm::length(glm::cross(p, sun)) < primary.equatorial_radius_km) continue;
            const glm::dvec3 rel = center + p;
            const double distance = glm::length(rel);
            if (distance <= radius) continue;
            const double sigma = std::max(0.5 * radius, kDustMinPx * distance / px_per_radian);
            const double phase = 0.5 * (1.0 - glm::dot(rel / distance, sun));
            // The shader divides luminosity by 2 pi sigma^2. Outside the
            // event the flux scales with the projected area. In the event
            // keep a readable peak for subpixel detections and fade the past.
            const double weight = i == 0 ? 1.0 : 0.17 * (1.0 - static_cast<double>(i) / (kHistory + 1));
            const double peak = sigma * sigma * (0.25 + track.diameter_m);
            const double area = glm::mix(i == 0 ? 0.12 * radius * radius : 0.0, peak, gain);
            DustSplat point;
            point.position = glm::vec3(rel);
            point.sigma_km = static_cast<float>(sigma);
            point.color = i == 0 ? glm::vec3(1.0f, 0.93f, 0.79f) : glm::vec3(0.51f, 0.79f, 1.0f);
            point.luminosity = static_cast<float>(2.0 * kPi * phase * area * weight);
            splats.push_back(point);
        }
    }
    return static_cast<float>(gain);
}

void SceneRenderer::add_accretion_gas(const Simulation& sim, const CameraView& view)
{
    const Scene& scene = sim.scene();
    const double time = sim.animation_time();
    std::vector<DustSplat>& splats = m_accretion_glow.splats();
    std::vector<AccretionGlowItem>& glows = m_accretion_glow.items();
    splats.clear();
    glows.clear();
    m_accretion_items.clear();
    for (const Body& gainer : scene.bodies) {
        const AccretionDisk* disk = gainer.accretion_disk.get();
        if (!gainer.visible || !disk || !disk->illustrative_torus) {
            continue;
        }
        const Body& donor = scene.bodies[static_cast<size_t>(gainer.synchronous_with)];
        const double radius = disk->outer_radius_km;
        const double l1 = (glm::length(donor.world_position - gainer.world_position) - donor.roche->l1_km) / radius;
        const glm::dvec3 center = gainer.world_position - view.position;
        const double core = gainer.equatorial_radius_km;
        PlumeDrawItem volume;
        volume.type = PlumeDrawItem::Accretion;
        volume.model = glm::translate(glm::mat4(1.0f), glm::vec3(center)) * glm::mat4(glm::mat3(gainer.orientation));
        volume.to_local = glm::mat3(glm::transpose(gainer.orientation));
        volume.camera_local = glm::vec3(glm::transpose(gainer.orientation) * -center);
        volume.box_max = glm::vec3(1.24 * radius, 1.24 * radius, 2.0 * disk->half_height_km);
        volume.box_min = -volume.box_max;
        volume.planet_radius = static_cast<float>(core);
        const double opening = std::min(1.35 * core, 0.5 * (radius + core));
        volume.shape = glm::vec4(radius, disk->half_height_km, opening, 0.0);
        volume.density = static_cast<float>(11.2 / radius);
        volume.phase = accretion_turns(time);
        if (donor.visible) {
            volume.occluder_count = 1;
            const glm::dvec3 local = glm::transpose(gainer.orientation) * (donor.world_position - gainer.world_position);
            volume.occluders[0] = glm::vec4(glm::vec3(local), static_cast<float>(donor.roche->volume_radius_km));
        }
        m_accretion_items.push_back(volume);

        // The splats have no depth to test against: the two stars hide them instead.
        AccretionGlowItem glow_item;
        glow_item.first = static_cast<uint32_t>(splats.size());
        glow_item.to_local = volume.to_local;
        glow_item.center = glm::vec3(center);
        glow_item.occluder_count = 1;
        glow_item.occluder_radii[0] = glm::vec3(static_cast<float>(core));
        if (donor.visible) {
            // The Roche lobe as an ellipsoid from its far side to L1.
            const RocheSurface& lobe = *donor.roche;
            const glm::dvec3 local = glm::transpose(gainer.orientation) * (donor.world_position - gainer.world_position);
            const glm::dvec3 toward_gainer = -glm::normalize(local);
            glow_item.occluder_count = 2;
            glow_item.occluder_centers[1] = glm::vec3(local + 0.5 * (lobe.l1_km - lobe.back_km) * toward_gainer);
            glow_item.occluder_radii[1] = glm::vec3(glm::dvec3(0.5 * (lobe.l1_km + lobe.back_km), lobe.side_km,
                                                               lobe.pole_km));
        }

        const auto glow = [&](const glm::dvec3& p, double width, const glm::vec3& color, double intensity) {
            const double sigma = width * radius;
            splats.push_back({glm::vec3(center + gainer.orientation * (p * radius)), static_cast<float>(sigma), color,
                             static_cast<float>(intensity * kTwoPi * sigma * sigma)});
        };

        const glm::vec3 stream_blue(0.48f, 0.69f, 1.0f);
        const glm::vec3 impact_color(1.0f, 0.67f, 0.51f);
        // Two overlapping strands follow the inward, prograde bend from L1.
        constexpr int kStreamSamples = 96;
        for (int i = 0; i < kStreamSamples; ++i) {
            const double u = std::fmod((i + 0.5) / kStreamSamples + time / 4.0, 1.0);
            const double r = std::lerp(l1 + 0.015, 0.93, u);
            const double phi = 0.31 * u * u;
            const double pulse = 0.70 + 0.30 * std::sin(0.9 * i + 13.0 * u);
            const double fade = glm::smoothstep(0.0, 0.11, u) * (1.0 - glm::smoothstep(0.82, 1.0, u));
            const glm::vec3 color = glm::mix(stream_blue, impact_color, static_cast<float>(u * u * u));
            const glm::dvec3 p(r * std::cos(phi), r * std::sin(phi), 0.014 * std::sin(8.0 * u) * u);
            glow(p, 0.008 + 0.013 * u, color, 0.056 * fade * pulse);
            const glm::dvec3 wisp(0.0, 0.013 * u * std::sin(i * 2.40), 0.013 * u * std::cos(i * 2.40));
            glow(p + wisp, 0.018 + 0.017 * u, color, 0.010 * fade);
        }
        glow({std::cos(0.22), std::sin(0.22), 0.0}, 0.039, impact_color, 0.28);

        const glm::vec3 jet_blue(0.33f, 0.64f, 1.0f);
        const glm::vec3 jet_base(0.69f, 0.83f, 1.0f);
        const double core_radius = gainer.equatorial_radius_km / radius;
        constexpr int kInnerSamples = 48;
        for (int i = 0; i < kInnerSamples; ++i) {
            const double phi = kTwoPi * (i + 0.5) / kInnerSamples;
            const double r = 1.17 * core_radius;
            glow({r * std::cos(phi), r * std::sin(phi), 0.024 * std::sin(3.0 * phi)}, 0.047, jet_base, 0.027);
        }
        constexpr int kJetSamples = 104;
        for (const double sign : {-1.0, 1.0}) {
            glow({0.0, 0.0, sign * 1.12 * core_radius}, 0.073, jet_base, 0.17);
            for (int i = 0; i < kJetSamples; ++i) {
                const double u = std::fmod((i + 0.5) / kJetSamples + time / 5.0, 1.0);
                const double z = sign * (0.87 * core_radius + 1.13 * u);
                const double spread = 0.004 + 0.019 * u;
                const double spiral = i * 2.40 + sign * 11.0 * u;
                const glm::dvec3 p(0.042 * z + spread * std::cos(spiral),
                                  -0.028 * z + spread * std::sin(spiral), z);
                const double fade = glm::smoothstep(0.0, 0.08, u) * (1.0 - glm::smoothstep(0.52, 1.0, u));
                const double pulse = 0.72 + 0.28 * std::sin(31.0 * u - 0.8 * time + sign);
                const glm::vec3 color = glm::mix(jet_base, jet_blue, static_cast<float>(u));
                glow(p, 0.009 + 0.017 * u, color, 0.049 * fade * pulse);
                glow(p, 0.032 + 0.041 * u, jet_blue, 0.005 * fade);
            }
        }
        glow_item.count = static_cast<uint32_t>(splats.size()) - glow_item.first;
        glows.push_back(glow_item);
    }
}

void SceneRenderer::build_orbit_lines(const Simulation& sim, const OutputView& output_view, const ViewOptions& options)
{
    const Scene& scene = sim.scene();
    const CameraView& view = output_view.camera;
    const std::vector<float>& fades = output_view.body_fades;
    m_orbits.begin();
    if (!options.orbits) {
        return;
    }
    const glm::dvec3& cam = view.position;
    const int active = scene.active_event();
    if (active >= 0 && scene.events[static_cast<size_t>(active)].hide_orbits) {
        return;
    }
    const SceneEvent* quiet = active >= 0 && scene.events[static_cast<size_t>(active)].focus_orbits_only
                                  ? &scene.events[static_cast<size_t>(active)]
                                  : nullptr;

    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        // An orbit fades with its body; a travelled path (e.g. a spacecraft's
        // tour) stays while its host system is shown.
        const int host = scene.satellite_host(static_cast<int>(i));
        if (quiet && (scene.bodies[i].parent != quiet->focus || scene.bodies[i].kind == BodyKind::Spacecraft) &&
            std::none_of(quiet->trails.begin(), quiet->trails.end(),
                         [&](const SceneEvent::Trail& t) { return t.body == static_cast<int>(i); })) {
            continue;
        }
        const TrailMode mode = scene.trail_mode(static_cast<int>(i));
        const float fade = mode == TrailMode::History
                               ? (host >= 0 ? fades[static_cast<size_t>(host)] : 1.0f)
                               : fades[i];
        if (fade <= 0.0f) {
            continue;
        }
        scene.trail(static_cast<int>(i), sim.clock().t_tdb, kTrailPoints, m_trail_points, m_trail_fades);
        if (m_trail_points.size() < 2) {
            continue;
        }
        if (mode == TrailMode::Orbit && !scene.frame_is_rotating()) {
            // Real time per orbit, from its length and the current speed (within a
            // factor of a few on eccentric orbits, which is enough here).
            double length = 0.0;
            for (size_t k = 1; k < m_trail_points.size(); ++k) {
                length += glm::length(m_trail_points[k] - m_trail_points[k - 1]);
            }
            const int parent = scene.bodies[i].parent;
            const double speed = glm::length(scene.icrf_state_at(static_cast<int>(i), sim.clock().t_tdb).velocity -
                                             scene.icrf_state_at(parent, sim.clock().t_tdb).velocity);
            const double real_period = speed > 0.0 ? length / (speed * sim.clock().warp) : 1e30;
            const float even = static_cast<float>(
                std::clamp((kEvenOrbitSlowS - real_period) / (kEvenOrbitSlowS - kEvenOrbitFastS), 0.0, 1.0));
            for (float& f : m_trail_fades) {
                f += (kEvenOrbitFade - f) * even;
            }
        }
        m_line_points.clear();
        for (size_t k = 0; k < m_trail_points.size(); ++k) {
            m_line_points.emplace_back(to_render(m_trail_points[k], cam), m_trail_fades[k]);
        }
        m_orbits.add_line(m_line_points, glm::vec4(scene.bodies[i].orbit_color, kOrbitOpacity * fade));
    }

    // A precessing jet's mean axis (ephem/jet.hpp), through the heights where its nozzle
    // leans: the guide that the nozzle swings around.
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& body = scene.bodies[i];
        if (!body.jet || !body.jet->precesses || !body.visible || quiet) {
            continue;
        }
        // Only in views of the leaning nozzle (half the view's height between where the
        // lean is full and where it ends), and short of the camera.
        const double m_km = body.gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
        const double* tilt = body.jet->precession.tilt_m;
        const double distance = glm::length(cam - body.world_position);
        const double scale = distance / view.focal_y / m_km;
        const double shown = glm::smoothstep(std::log(tilt[1]), std::log(2.0 * tilt[1]), std::log(scale)) *
                             (1.0 - glm::smoothstep(std::log(0.5 * tilt[2]), std::log(tilt[2]), std::log(scale)));
        if (shown <= 0.0) {
            continue;
        }
        const double reach = std::min(tilt[3] * m_km, 0.5 * distance);
        const glm::dvec3 axis = scene.current_transform().direction_to_display(body.pole);
        m_line_points.clear();
        constexpr int kAxisPoints = 33;
        for (int k = 0; k < kAxisPoints; ++k) {
            const double s = 2.0 * k / (kAxisPoints - 1) - 1.0;
            m_line_points.emplace_back(to_render(body.world_position + axis * (s * reach), cam), 0.0f);
        }
        m_orbits.add_line(m_line_points,
                          glm::vec4(kJetAxisColor, kJetAxisOpacity * static_cast<float>(shown) * (i < fades.size() ? fades[i] : 1.0f)),
                          1.0f);
    }

    // Lines of apsides, one per periapsis within the trail: from the periapsis
    // through the parent out to the following apoapsis, fading with age like
    // the trail. They turn by the apsidal advance each orbit. The
    // part over the parent (or a black hole's disk) is left out.
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& body = scene.bodies[i];
        if (!body.mark_periapsides || !body.visible || fades[i] <= 0.0f) {
            continue;
        }
        const Body& parent = scene.bodies[static_cast<size_t>(body.parent)];
        double gap = parent.equatorial_radius_km * 1.5;
        if (parent.kind == BodyKind::BlackHole) {
            const double m_km = parent.gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
            gap = std::max(parent.disk_outer_m, 6.0) * m_km; // the disk, or the shadow (~5.2 M)
        }
        const int index = static_cast<int>(i);
        const double span = scene.trail_history_days(index) * kSecondsPerDay;
        const FrameTransform& transform = scene.current_transform();
        const glm::vec3 color = glm::mix(body.orbit_color, glm::vec3(1.0f), 0.5f);
        const std::vector<double> times = scene.periapsis_times(index, sim.clock().t_tdb - span, sim.clock().t_tdb);
        for (size_t k = 0; k < times.size(); ++k) {
            const double tp = times[k];
            // Apoapsis: half an anomalistic period later (or earlier, for the latest).
            const double half = 0.5 * (k + 1 < times.size() ? times[k + 1] - tp : (k > 0 ? tp - times[k - 1] : 0.0));
            if (half <= 0.0) {
                continue;
            }
            const glm::dvec3 center = scene.icrf_state_at(body.parent, tp).position;
            const glm::dvec3 peri = scene.icrf_state_at(index, tp).position - center;
            const glm::dvec3 apo = scene.icrf_state_at(index, tp + half).position -
                                   scene.icrf_state_at(body.parent, tp + half).position;
            const float age = static_cast<float>((sim.clock().t_tdb - tp) / span);
            // Each side along its own apsis: with apsidal advance the apoapsis
            // is not opposite the periapsis but turned by half the advance.
            for (const glm::dvec3& apsis : {peri, apo}) {
                const double r = glm::length(apsis);
                if (r <= gap) {
                    continue; // the whole side lies within the gap
                }
                const glm::dvec3 dir = apsis / r;
                m_line_points.clear();
                m_line_points.emplace_back(to_render(transform.to_display(center + dir * r), cam), age);
                m_line_points.emplace_back(to_render(transform.to_display(center + dir * gap), cam), age);
                m_orbits.add_line(m_line_points, glm::vec4(color, kOrbitOpacity * fades[i]));
            }
        }
    }
}

// The active event's orbit snapshots (SceneEvent::orbit_snapshots): each orbit whole, the
// older ones fainter, with its periapsis line (from the periapsis in toward the center,
// fading); an orbit without general relativity in grey.
void SceneRenderer::build_orbit_snapshots(const Simulation& sim, const OutputView& output_view,
                                          const ViewOptions& options)
{
    const Scene& scene = sim.scene();
    const int event = scene.active_event();
    if (!options.orbits || event < 0) {
        return;
    }
    const OrbitSnapshots& snaps = scene.events[static_cast<size_t>(event)].orbit_snapshots;
    if (!snaps.enabled()) {
        return;
    }
    const Body& body = scene.bodies[static_cast<size_t>(snaps.body)];
    const Body& center = scene.bodies[static_cast<size_t>(snaps.center)];
    const glm::dvec3& cam = output_view.camera.position;
    const double gap = center.equatorial_radius_km * 1.5;
    constexpr int kSnapshotPoints = 720;
    auto add = [&](const KeplerElements& el, const glm::vec3& color, float opacity) {
        m_line_points.clear();
        for (int k = 0; k <= kSnapshotPoints; ++k) {
            const double nu = kTwoPi * k / kSnapshotPoints;
            m_line_points.emplace_back(to_render(scene.orbit_snapshot_point(snaps, el, nu), cam), 0.0f);
        }
        m_orbits.add_line(m_line_points, glm::vec4(color, opacity), 1.0f);
        const glm::dvec3 peri = scene.orbit_snapshot_point(snaps, el, 0.0);
        const glm::dvec3 out = peri - center.world_position;
        if (glm::length(out) <= gap) {
            return;
        }
        m_line_points.clear();
        m_line_points.emplace_back(to_render(peri, cam), 0.0f);
        m_line_points.emplace_back(to_render(center.world_position + glm::normalize(out) * gap, cam), 1.0f);
        m_orbits.add_line(m_line_points, glm::vec4(glm::mix(color, glm::vec3(1.0f), 0.5f), opacity), 0.2f);
    };
    const glm::vec3 newtonian_color = glm::mix(body.orbit_color, glm::vec3(0.55f), 0.6f);
    const size_t n = snaps.orbits.size();
    for (size_t k = 0; k < n; ++k) {
        const OrbitSnapshot& snap = snaps.orbits[k];
        const float age = n > 1 ? static_cast<float>(k) / static_cast<float>(n - 1) : 1.0f;
        add(snap.elements, body.orbit_color, kOrbitOpacity * (0.3f + 0.7f * age));
        if (snap.newtonian) {
            add(newtonian_elements(snap, center.gm_km3_s2, snaps.newtonian_from_tdb), newtonian_color, kOrbitOpacity);
        }
    }
}

void SceneRenderer::build_pulsar_lines(const Simulation& sim, const OutputView& output_view, size_t body_index)
{
    const Scene& scene = sim.scene();
    const Body& body = scene.bodies[body_index];
    const Body::Pulsar& pulsar = body.pulsar;
    glm::dmat3 axes;
    if (!pulsar_corotating_axes(scene, body, sim.clock().t_tdb, sim.animation_time(), axes)) {
        return;
    }
    const CameraView& view = output_view.camera;
    const glm::dvec3& cam = view.position;
    // Faded out while the light cylinder is a few pixels across.
    const double distance = glm::length(body.world_position - cam);
    const double pixels = 0.5 * view.viewport.y * view.focal_y * pulsar.light_cylinder_km / std::max(distance, 1.0);
    const double opacity = kMagneticLineOpacity * output_view.body_fades[body_index] * field_line_size_fade(0.25 * pixels);
    if (opacity <= 0.0) {
        return;
    }
    const glm::vec4 closed_color(kPulsarClosedColor, static_cast<float>(opacity));
    const glm::vec4 open_color(pulsar.beam_color, static_cast<float>(opacity));
    for (const Body::Pulsar::FieldLine& line : pulsar.field_lines) {
        m_line_points.clear();
        for (const glm::dvec4& p : line.points) {
            m_line_points.emplace_back(to_render(body.world_position + axes * glm::dvec3(p), cam), static_cast<float>(p.w));
        }
        m_orbits.add_line(m_line_points, line.open ? open_color : closed_color, 0.0f);
    }
    // The light cylinder, where corotation would reach the speed of light: its circle in the
    // spin equator.
    m_line_points.clear();
    constexpr int kSegments = 128;
    for (int k = 0; k <= kSegments; ++k) {
        const double a = kTwoPi * k / kSegments;
        const glm::dvec3 p = pulsar.light_cylinder_km * (std::cos(a) * axes[0] + std::sin(a) * axes[1]);
        m_line_points.emplace_back(to_render(body.world_position + p, cam), 0.0f);
    }
    m_orbits.add_line(m_line_points, glm::vec4(kPulsarClosedColor, static_cast<float>(kLightCylinderOpacity * opacity)), 0.0f);
}

void SceneRenderer::build_magnetic_lines(const Simulation& sim, const OutputView& output_view,
                                         const ViewOptions& options)
{
    const Scene& scene = sim.scene();
    const int event = scene.active_event();
    const SceneEvent* active = event >= 0 ? &scene.events[static_cast<size_t>(event)] : nullptr;
    const bool show_lines = options.magnetic_view == 1 || (options.magnetic_view == 0 && active && active->magnetic_lines);
    const bool show_tubes = options.magnetic_view == 1 || (options.magnetic_view == 0 && active && active->flux_tubes);
    if (!show_lines && !show_tubes) {
        return;
    }
    const CameraView& view = output_view.camera;
    const glm::dvec3& cam = view.position;
    const double t = sim.clock().t_tdb;
    // An event is about its focus; Jupiter's lines would hang behind Ganymede's.
    const int only = options.magnetic_view == 0 ? active->focus : -1;
    for (size_t i = 0; i < scene.bodies.size(); ++i) {
        const Body& body = scene.bodies[i];
        const BodyMagneticField& field = body.magnetic_field;
        // With a moon in focus, its parent still draws the lines that reach that moon: the
        // moon's own open lines (Ganymede's) run on into them.
        // A barycenter in focus stands for its stars (YY Gem's pair).
        const bool focused = only < 0 || static_cast<int>(i) == only ||
            (body.parent == only && scene.bodies[static_cast<size_t>(only)].kind == BodyKind::Barycenter);
        if (show_lines && focused && body.visible && !body.pulsar.field_lines.empty()) {
            build_pulsar_lines(sim, output_view, i);
            continue;
        }
        const bool parent_of_focus = !focused && scene.bodies[static_cast<size_t>(only)].parent == static_cast<int>(i);
        if (!field.model || !body.visible || !(focused || (parent_of_focus && show_tubes && body.aurora.jovian))) {
            continue;
        }
        const double distance = glm::length(body.world_position - cam);
        const double pixels_per_radius =
            0.5 * view.viewport.y * view.focal_y * field.reference_radius_km / std::max(distance, 1.0);
        const double opacity = kMagneticLineOpacity * output_view.body_fades[i] *
            field_line_visibility(magnetic_rotation_deg_per_day(body), sim.clock().warp) *
            field_line_size_fade(pixels_per_radius);
        if (opacity <= 0.0) {
            continue;
        }
        // The model's axes in the display frame, scaled from radii to km.
        const glm::dmat3 axes = body.orientation * magnetic_model_to_body(body, t) * field.reference_radius_km;
        if (show_lines && focused) {
            field.lines_in_view = true;
            const double source_surface = field.model->source_surface();
            for (const std::vector<glm::dvec4>& line : field.lines) {
                m_line_points.clear();
                for (const glm::dvec4& p : line) {
                    m_line_points.emplace_back(to_render(body.world_position + axes * glm::dvec3(p), cam),
                                               static_cast<float>(p.w));
                }
                // Through the source surface: the line runs along the field, so its far end
                // tells which way it points there.
                glm::vec3 color = field.color;
                if (source_surface > 0.0 && glm::length(glm::dvec3(line.back())) > source_surface) {
                    color = field.outward_color;
                } else if (source_surface > 0.0 && glm::length(glm::dvec3(line.front())) > source_surface) {
                    color = field.inward_color;
                }
                m_orbits.add_line(m_line_points, glm::vec4(color, static_cast<float>(opacity)), 0.0f);
            }
        }
        if (!show_tubes || !body.aurora.jovian) {
            continue;
        }
        const double fade = opacity / kMagneticLineOpacity;
        for (int moon = 0; moon < 3; ++moon) {
            const glm::dvec3& p = body.jovian_moons[static_cast<size_t>(moon)];
            if (p == glm::dvec3(0.0) || (parent_of_focus && scene.bodies[static_cast<size_t>(only)].name != JovianAurora::kMoons[static_cast<size_t>(moon)])) {
                continue;
            }
            for (int wing = 0; wing < 2; ++wing) {
                for (int south = 0; south < 2; ++south) {
                    if (!body.aurora.jovian->flux_tube(moon, south != 0, p, wing != 0, m_tube_line)) {
                        continue;
                    }
                    m_line_points.clear();
                    for (const glm::dvec3& q : m_tube_line) {
                        m_line_points.emplace_back(to_render(body.world_position + body.orientation * q, cam), 0.0f);
                    }
                    const glm::vec4 color = wing != 0
                        ? glm::vec4(kAlfvenWingColor, static_cast<float>(kAlfvenWingOpacity * fade))
                        : glm::vec4(field.color, static_cast<float>(kFieldLineToMoonOpacity * fade));
                    m_orbits.add_line(m_line_points, color, 1.0f);
                }
            }
        }
    }
}

void SceneRenderer::build_magnetospheres(const Simulation& sim, const OutputView& output_view,
                                         const ViewOptions& options)
{
    const Scene& scene = sim.scene();
    if (options.magnetosphere_view == 2) {
        return;
    }
    // Always: every body's, under its typical wind. Otherwise the active event's list.
    m_magnetosphere_states.clear();
    if (options.magnetosphere_view == 1) {
        for (size_t i = 0; i < scene.bodies.size(); ++i) {
            if (scene.bodies[i].magnetosphere.enabled()) {
                MagnetosphereState state;
                state.body = static_cast<int>(i);
                state.wind = scene.bodies[i].magnetosphere.typical;
                state.recorded = true;
                m_magnetosphere_states.push_back(state);
            }
        }
    } else if (const int event = scene.active_event(); event >= 0) {
        m_magnetosphere_states = scene.events[static_cast<size_t>(event)].magnetosphere;
    }
    const CameraView& view = output_view.camera;
    const double t = sim.clock().t_tdb;
    const glm::dmat3 to_display = glm::transpose(scene.current_transform().axes);
    for (const MagnetosphereState& state : m_magnetosphere_states) {
        const size_t index = static_cast<size_t>(state.body);
        const Body& body = scene.bodies[index];
        const BodyMagnetosphere& sphere = body.magnetosphere;
        if (!body.visible) {
            continue;
        }
        const SolarWind wind = scene.magnetosphere_wind(state, t, sim.clock().warp);
        const BoundarySurface pause = magnetopause(sphere, wind);
        const double distance = glm::length(body.world_position - view.position);
        const double pixels = 0.5 * view.viewport.y * view.focal_y * pause.nose() * sphere.radius_km / std::max(distance, 1.0);
        // Not output_view.body_fades: a magnetosphere is far larger than its planet's dot.
        const double opacity = kMagnetosphereOpacity * (state.faint ? kMagnetosphereFaint : 1.0) *
                               field_line_size_fade(0.25 * pixels);
        if (opacity <= 0.0) {
            continue;
        }
        const glm::dmat3 axes = to_display * scene.magnetosphere_axes(state.body, t, wind) * sphere.radius_km;
        const double tail = state.tail_radii > 0.0 ? state.tail_radii : sphere.tail_radii;
        const BoundarySurface shock = bow_shock(sphere, wind);
        // A surface shown for comparison goes without its shock.
        for (int which = 0; which < (state.faint ? 1 : 2); ++which) {
            // The shock is drawn less far back: it only widens.
            boundary_wireframe(which == 0 ? pause : shock, which == 0 ? tail : 0.35 * tail, which == 0 && !state.faint ? 12 : 8,
                               m_magnetosphere_lines);
            const glm::vec3 color = which == 0 ? sphere.color : sphere.shock_color;
            const double gain = which == 0 ? 1.0 : kBowShockOpacity;
            for (const std::vector<glm::dvec4>& line : m_magnetosphere_lines) {
                m_line_points.clear();
                for (const glm::dvec4& p : line) {
                    m_line_points.emplace_back(to_render(body.world_position + axes * (sphere.center_offset_radii + glm::dvec3(p)), view.position),
                                               static_cast<float>(p.w));
                }
                m_orbits.add_line(m_line_points, glm::vec4(color, static_cast<float>(opacity * gain)), 0.25f);
            }
        }
    }
}

void SceneRenderer::build_habitable_zones(const Simulation& sim, const OutputView& output_view,
                                          const ViewOptions& options)
{
    m_zone_items.clear();
    const Scene& scene = sim.scene();
    const int event = scene.active_event();
    const bool shown = options.habitable_zone_view == 1 ||
        (options.habitable_zone_view == 0 && event >= 0 && scene.events[static_cast<size_t>(event)].habitable_zone);
    if (!shown) {
        return;
    }
    find_habitable_zones(scene, m_zones);
    const glm::dvec3& cam = output_view.camera.position;
    for (const HabitableZone& zone : m_zones) {
        // Plane axes: x and y in the plane, z along its normal.
        const glm::dvec3 z = glm::normalize(zone.normal);
        const glm::dvec3 x = glm::normalize(
            glm::cross(std::abs(z.x) < 0.9 ? glm::dvec3(1.0, 0.0, 0.0) : glm::dvec3(0.0, 1.0, 0.0), z));
        const glm::dmat3 axes(x, glm::cross(z, x), z);
        HabitableZoneDrawItem item;
        item.model = glm::translate(glm::mat4(1.0f), to_render(zone.center, cam)) * glm::mat4(glm::mat3(axes * kAuKm));
        item.inner_au = static_cast<float>(zone.inner_km / kAuKm);
        item.outer_au = static_cast<float>(zone.outer_km / kAuKm);
        item.star_count = zone.count;
        for (int k = 0; k < zone.count; ++k) {
            const glm::dvec3 offset = scene.bodies[static_cast<size_t>(zone.stars[static_cast<size_t>(k)])].world_position -
                                      zone.center;
            item.stars[static_cast<size_t>(k)] = glm::vec4(glm::vec3(glm::transpose(axes) * offset / kAuKm), 0.0f);
            const HabitableZoneFlux& w = zone.weights_au2[static_cast<size_t>(k)];
            item.weights[static_cast<size_t>(k)] = glm::vec4(static_cast<float>(w.recent_venus), static_cast<float>(w.runaway_greenhouse),
                                                             static_cast<float>(w.maximum_greenhouse), static_cast<float>(w.early_mars));
        }
        item.near_start_km = static_cast<float>(kHabitableZoneNearStart * zone.width_km);
        item.near_end_km = static_cast<float>(kHabitableZoneNearEnd * zone.width_km);
        m_zone_items.push_back(item);
    }
}

void SceneRenderer::draw_stars(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const Simulation& sim,
                               const OutputView& output_view, int neutron_star, float neutron_star_blend)
{
    // Stars: sprites at their real positions (depth-tested against bodies).
    // Without a star body, the sun is drawn as a direction at infinity.
    const Scene& scene = sim.scene();
    const CameraView& view = output_view.camera;
    const float viewport_half = 0.5f * view.viewport.y * view.focal_y;
    bool any_star = false;
    const bool enhanced = scene.corona.enabled && scene.active_event() >= 0 &&
        scene.events[static_cast<size_t>(scene.active_event())].corona_enhanced;
    const float visible = enhanced ? 0.0f : (scene.corona.enabled ?
        static_cast<float>(solar_visible_fraction(scene, view)) : 1.0f);
    m_beam_items.clear();
    // Stars shown as bright as observed (eta Carinae's eruptions).
    const ObservedLightCurve& observed = scene.observed_light_curve;
    for (const Body& body : scene.bodies) {
        if (body.kind != BodyKind::Star || !body.visible) {
            continue;
        }
        any_star = true;
        const size_t index = static_cast<size_t>(&body - scene.bodies.data());
        const bool bent_surface = static_cast<int>(index) == neutron_star;
        // A star bent around a black hole shows at each image, brightened or dimmed by the
        // image's magnification (a point's light; a resolved disk keeps its surface brightness).
        const BodyLens* lens =
            index < output_view.lens.size() && output_view.lens[index].lensed ? &output_view.lens[index] : nullptr;
        const glm::dvec3 to_star = body.world_position - view.position;
        const double distance = glm::length(to_star);
        SunPass::Star s;
        s.position = glm::vec3(to_star);
        s.finite = true;
        s.glow_gain = visible;
        const AccretionDisk* disk = body.accretion_disk.get();
        const bool disk_donor = disk_fed_by(scene, body) != nullptr;
        const double visible_radius = disk ? disk->outer_radius_km
                                    : disk_donor ? body.roche->volume_radius_km : body.equatorial_radius_km;
        s.angular_radius = static_cast<float>(visible_radius / distance);
        s.color = glm::vec3(blackbody_linear_srgb(disk ? disk->rim_temperature_k : body.temperature_k));
        s.magnitude = static_cast<float>(apparent_magnitude(body.luminosity_solar, distance));
        s.display_gain = static_cast<float>(observed_star_display_gain(
            observed, static_cast<int>(&body - scene.bodies.data()), sim.clock().t_tdb));
        s.draw_disk = s.angular_radius * viewport_half < 3.0f; // otherwise the sphere shows it
        if (disk) {
            s.glow_gain = 0.0f; // The buried star has no independent glare.
        } else if (disk_donor && !s.draw_disk && !lens) {
            // A center-depth sprite cuts a hard line across the nearby disk
            // and the far side of the donor's Roche cusp.
            s.finite = false;
            s.glow_gain *= 0.52f;
        }
        if (bent_surface) {
            s.draw_disk = false;
            s.glow_gain *= std::lerp(1.0f, 0.15f, neutron_star_blend);
        }
        if (!body.flares.empty()) { // compressed as magnitudes are (observed_star_display_gain)
            s.display_gain *= static_cast<float>(std::pow(body_flare_factor(body, sim.clock().t_tdb), 0.56));
        }
        // A thick disk in scattered light dims the star behind it.
        if (scene.disk.thick && scene.disk.enabled()) {
            const int event = scene.active_event();
            const bool scattered = event < 0 || (!scene.events[static_cast<size_t>(event)].nebula_infrared &&
                                                 !scene.events[static_cast<size_t>(event)].disk_millimeter &&
                                                 !scene.events[static_cast<size_t>(event)].disk_gas);
            if (scattered) {
                const glm::dmat3 to_icrf = scene.current_transform().axes;
                const glm::dvec3 from =
                    to_icrf * (view.position - scene.bodies[static_cast<size_t>(scene.disk.center)].world_position) / kAuKm;
                const double dimming = std::exp(-disk_optical_depth(scene.disk, from, to_icrf * (to_star / distance), distance / kAuKm));
                s.display_gain *= static_cast<float>(dimming);
                s.glow_gain *= static_cast<float>(dimming);
            }
        }
        glm::dvec3 beams[2];
        if (pulsar_beams(scene, body, sim.clock().t_tdb, sim.animation_time(), beams)) {
            const glm::dvec3 to_camera = -to_star / distance;
            const double half_angle = body.pulsar.beam_half_angle_deg * kDegToRad;
            double flash = 0.0;
            for (const glm::dvec3& axis : beams) {
                flash += pulsar_beam_flash(body.pulsar, axis, to_camera);
                BeamDrawItem beam;
                beam.apex = glm::vec3(to_star);
                beam.axis = glm::vec3(axis);
                beam.length_km = static_cast<float>(kBeamLengthPerDistance * distance);
                beam.half_angle_rad = static_cast<float>(half_angle);
                beam.color = body.pulsar.beam_color;
                beam.intensity = kBeamIntensity;
                m_beam_items.push_back(beam);
            }
            s.display_gain *= static_cast<float>(1.0 + kBeamFlashGain * flash);
        }
        if (!lens) {
            m_sun.draw(cmd, pass, view, s);
            continue;
        }
        for (int k = 0; k < 2; ++k) {
            if (lens->found & (1 << k)) {
                const LensedView& image = lens->images[k];
                SunPass::Star lensed = s;
                lensed.position = glm::vec3(image.offset);
                lensed.angular_radius = static_cast<float>(visible_radius * image.angular_radius_per_km);
                lensed.magnitude = s.magnitude - static_cast<float>(2.5 * std::log10(std::abs(image.magnification)));
                lensed.draw_disk = lensed.angular_radius * viewport_half < 3.0f;
                m_sun.draw(cmd, pass, view, lensed);
            }
        }
    }
    if (!any_star) {
        const glm::dvec3 to_sun = scene.sun_position() - view.position;
        const double distance = glm::length(to_sun);
        SunPass::Star s;
        s.position = glm::vec3(to_sun / distance);
        s.finite = false;
        s.glow_gain = visible;
        s.angular_radius = static_cast<float>(kSunRadiusKm / distance);
        s.color = glm::vec3(blackbody_linear_srgb(5772.0)); // IAU 2015 B3 nominal solar Teff
        s.magnitude = static_cast<float>(apparent_magnitude(1.0, distance));
        m_sun.draw(cmd, pass, view, s);
    }
}

void SceneRenderer::add_aurora_items(const Simulation& sim, const OutputView& output_view, size_t index,
                                     const BodyDrawItem& lit, bool ultraviolet)
{
    const Scene& scene = sim.scene();
    const Body& body = scene.bodies[index];
    const AuroraModel model = body.aurora.model;
    SDL_GPUTexture* map = index < m_aurora_textures.size() ? m_aurora_textures[index] : nullptr;
    if (body.aurora.map && !map) {
        return;
    }
    const CameraView& view = output_view.camera;
    const double radius_km = body.equatorial_radius_km;
    const glm::dmat3 linear = body.orientation * glm::dmat3(glm::dvec3(radius_km, 0, 0),
                                                            glm::dvec3(0, body.equatorial_radius_b_km, 0),
                                                            glm::dvec3(0, 0, body.polar_radius_km));
    const glm::dmat3 to_unit = glm::inverse(linear);
    const auto set_profile = [&](AuroraDrawItem& a, const AuroraProfile& p) {
        a.pattern = static_cast<int>(p.pattern);
        a.vertical = static_cast<int>(p.vertical);
        a.lighting = static_cast<int>(p.lighting);
        a.bottom = static_cast<float>(1.0 + p.bottom_km / radius_km);
        a.top = static_cast<float>(1.0 + p.top_km / body.polar_radius_km);
        a.low_rgb = glm::vec3(p.low_rgb);
        a.high_rgb = glm::vec3(p.high_rgb);
        a.layers = glm::vec4(p.layers);
        a.blue_kr = static_cast<float>(p.blue_kr);
        a.diffuse_flux = static_cast<float>(p.diffuse_flux);
        a.map_gain = static_cast<float>(p.map_gain * (body.aurora.map ? body.aurora.map->range : 0.0));
        a.map_sun = glm::vec4(p.map_sun);
        a.sigma_km = static_cast<float>(p.sigma_km);
        a.oval = p.oval;
        for (size_t k = 0; k < p.table.size(); ++k) {
            a.table[k / 4][static_cast<int>(k % 4)] = p.table[k];
        }
    };

    AuroraDrawItem a;
    a.model = glm::translate(glm::mat4(1.0f), to_render(body.world_position, view.position)) *
              glm::mat4(glm::mat3(linear));
    a.to_unit = glm::mat3(to_unit);
    a.camera_unit = glm::vec3(to_unit * (view.position - body.world_position));
    a.km_per_unit = static_cast<float>(radius_km);
    a.polar_ratio = static_cast<float>(body.polar_radius_km / radius_km);
    a.sun = glm::vec3(glm::normalize(glm::transpose(body.orientation) * glm::dvec3(lit.sun_direction)));
    a.sun_angular_radius = lit.sun_angular_radius;
    a.time = static_cast<float>(sim.aurora_time());
    a.pixel_angle = 2.0f / (view.viewport.y * view.focal_y);
    const MoonAuroraState moon_state = sim.moon_aurora(static_cast<int>(index));
    set_profile(a, aurora_profile(model, ultraviolet, sim.aurora_kp(), moon_state));

    switch (model) {
    case AuroraModel::Earth: {
        // The pattern ignores the flattening, working in the unit-sphere frame.
        a.polar_ratio = 1.0f;
        // Magnetic noon: the sun's direction across the dipole axis.
        const glm::dvec3 pole = glm::normalize(to_unit * (body.orientation * geomagnetic_north_pole(scene.time())));
        const glm::dvec3 sun = glm::normalize(to_unit * glm::dvec3(lit.sun_direction));
        const glm::dvec3 noon = sun - glm::dot(sun, pole) * pole;
        a.pole = glm::vec3(pole);
        a.noon = glm::vec3(glm::length(noon) > 1e-9 ? glm::normalize(noon) : glm::normalize(glm::cross(pole, glm::dvec3(1, 0, 0))));
        a.sun = glm::vec3(sun);
        break;
    }
    case AuroraModel::Jupiter: {
        const glm::dmat3 north = JovianAurora::frame(false);
        const glm::dmat3 south = JovianAurora::frame(true);
        a.pole = glm::vec3(north[2]);
        a.noon = glm::vec3(north[0]);
        a.south_center = glm::vec3(south[2]);
        a.south_east = glm::vec3(south[0]);
        const auto& radii = body.aurora.jovian->radii;
        for (size_t k = 0; k < a.jovian_pattern.size(); ++k) {
            a.jovian_pattern[k] = glm::vec4(glm::vec2(radii[2 * k]), glm::vec2(radii[2 * k + 1]));
        }
        AuroraDrawItem spots = a;
        spots.jovian_pattern = {};
        set_profile(spots, jovian_footprint_profile());
        bool any = false;
        for (size_t k = 0; k < body.jovian_footprints.size(); ++k) {
            const glm::dvec3& p = body.jovian_footprints[k];
            const bool active = glm::dot(p, p) > 0.5;
            const double gain = kJovianFootprintGains[k / 2];
            spots.footprints[k] = glm::vec4(glm::vec3(p), active ? static_cast<float>(gain) : 0.0f);
            any = any || active;
            JovianAurora::Tail tail;
            if (!active || !body.aurora.jovian->footprint_tail(static_cast<int>(k / 2), k % 2 != 0,
                                                             body.jovian_moons[k / 2], tail)) continue;
            const glm::dvec3 center(tail[tail.size() / 2]);
            double radius = 0.0;
            for (size_t i = 0; i < tail.size(); ++i) {
                const glm::dvec3 direction(tail[i]);
                radius = std::max(radius, glm::length(direction - center));
                spots.jovian_pattern[kJovianTails + k * tail.size() + i] = glm::vec4(glm::vec3(direction), static_cast<float>(gain * tail[i].w));
            }
            spots.jovian_pattern[k] = glm::vec4(glm::vec3(center), static_cast<float>(radius));
        }
        // The beam spots of the three moons, then Io's reflected spots.
        for (size_t k = 0; k < body.jovian_secondary_spots.size(); ++k) {
            const glm::dvec3& p = body.jovian_secondary_spots[k];
            const double gain = k < 6 ? kJovianBeamSpotGain * kJovianFootprintGains[k / 2]
                                      : kJovianReflectedSpotGain * kJovianFootprintGains[0];
            spots.footprints[6 + k] = glm::vec4(glm::vec3(p), glm::dot(p, p) > 0.5 ? static_cast<float>(gain) : 0.0f);
        }
        if (any) {
            m_aurora_items.push_back(a);
            a = spots;
        }
        break;
    }
    case AuroraModel::Saturn:
        a.noon = glm::vec3(SaturnAurora::noon(glm::dvec3(a.sun)));
        a.after_rings = true;
        if (index < m_ring_textures.size() && m_ring_textures[index]) {
            a.ring_profile = m_ring_textures[index];
            a.ring_radii = glm::vec2(static_cast<float>(body.rings.inner_km), static_cast<float>(body.rings.outer_km));
        }
        break;
    case AuroraModel::Ganymede:
    case AuroraModel::Uranus:
    case AuroraModel::Neptune:
        a.map = map;
        break;
    case AuroraModel::Europa:
    case AuroraModel::Io:
    case AuroraModel::Callisto:
        a.pole = glm::vec3(moon_state.field);
        if (body.parent >= 0) {
            const Body& parent = scene.bodies[static_cast<size_t>(body.parent)];
            a.parent = glm::vec4(glm::vec3(to_unit * (parent.world_position - body.world_position)),
                                 static_cast<float>(parent.equatorial_radius_km / radius_km));
        }
        break;
    case AuroraModel::None:
    case AuroraModel::Mars:
        break;
    }
    m_aurora_items.push_back(a);
}

void SceneRenderer::render(const Frame& frame, const Simulation& sim, const OutputView& output_view,
                           const ViewOptions& options)
{
    SceneTargets& targets = *frame.targets;
    RenderProfile& profile = targets.profile;
    profile.begin(frame.cmd);
    profile.stage("Prepare");
    const CameraView& view = output_view.camera;
    const float time = static_cast<float>(sim.animation_time());

    m_black_hole.set_stars(m_starfield.sky_stars(), m_starfield.sky_cells(), m_starfield.milky_way());
    int neutron_star = -1;
    double largest_radius_px = kNeutronStarMinRadiusPx;
    if (m_black_hole.ready()) {
        const Scene& scene = sim.scene();
        for (size_t i = 0; i < scene.bodies.size(); ++i) {
            const Body& body = scene.bodies[i];
            if (!body.neutron_star || !body.visible) {
                continue;
            }
            const double distance = glm::length(view.position - body.world_position);
            if (distance > body.equatorial_radius_km) {
                const double radius_px = 0.5 * view.viewport.y * view.focal_y * body.equatorial_radius_km / distance;
                if (radius_px > largest_radius_px) {
                    largest_radius_px = radius_px;
                    neutron_star = static_cast<int>(i);
                }
            }
        }
    }
    const float neutron_star_blend = static_cast<float>(
        glm::smoothstep(kNeutronStarMinRadiusPx, kNeutronStarFullRadiusPx, largest_radius_px));
    build_body_items(sim, output_view, options, neutron_star);
    profile.stage("BuildLines");
    build_orbit_lines(sim, output_view, options);
    build_orbit_snapshots(sim, output_view, options);
    build_magnetic_lines(sim, output_view, options); // in the same pass, after the orbits
    build_magnetospheres(sim, output_view, options);
    profile.stage("BuildEffects");
    build_habitable_zones(sim, output_view, options);
    build_comet_items(sim, output_view, options);
    const float mapping = add_boulders(sim, view);
    add_accretion_gas(sim, view);

    // Uploads (copy passes) must precede the render passes.
    profile.stage("Upload");
    m_orbits.upload(frame.cmd);
    m_dust.upload(frame.cmd);
    profile.stage("KerrTrace");
    trace_black_hole(frame.cmd, frame.width, frame.height, options.star_brightness, sim, output_view,
                     targets.black_hole);
    profile.lens(targets.black_hole.work, targets.black_hole.scissor, frame.width, frame.height);
    profile.stage("Pinwheel");
    if (m_pinwheel.has_grains() && sim.pinwheel_visibility() > 0.0) {
        m_pinwheel.render(frame.cmd, targets.pinwheel, view, pinwheel_item(sim, output_view), frame.width,
                          frame.height);
    }
    profile.stage("AccretionGlow");
    m_accretion_glow.render(frame.cmd, targets.accretion_glow, view, frame.width, frame.height);
    profile.stage("Nebula");
    if (m_nebula.has_grains()) {
        build_nebula_items(sim, output_view);
        if (!m_nebula_items.empty()) {
            m_nebula.render(frame.cmd, targets.nebula, view, m_nebula_items, frame.width, frame.height);
        }
    }

    profile.stage("Corona");
    m_corona.render(frame.cmd, targets.corona, corona_uniforms(sim.scene(), view), frame.width, frame.height);
    profile.stage("Disk");
    m_disk.render(frame.cmd, targets.disk, disk_uniforms(sim.scene(), view, sim.clock().t_tdb), frame.width, frame.height);

    profile.stop();
    SDL_GPURenderPass* pass = targets.begin_scene_pass(frame.cmd, {0.0f, 0.0f, 0.0f, 1.0f});
    profile.stage("Sky");
    // Suppress the bright Galactic background for the moving-point map.
    const float sky = static_cast<float>(sim.sky_visibility()) * (1.0f - 0.996f * mapping);
    m_starfield.draw(frame.cmd, pass, view, options.star_brightness * sky, sky);

    SunLight sun;
    sun.ambient = kAmbient;
    profile.stage("Bodies");
    m_bodies.draw(frame.cmd, pass, view, sun, m_body_items);
    profile.stage("Scars");
    m_impacts.draw_scars(frame.cmd, pass, view, m_impact_scars);
    profile.stage("CoronaComposite");
    m_corona.composite(frame.cmd, pass, targets.corona);
    profile.stage("Atmospheres");
    m_atmospheres.draw(frame.cmd, pass, view, m_atmosphere_items);
    profile.stage("Auroras");
    m_auroras.draw(frame.cmd, pass, view, m_aurora_items);
    profile.stage("Plumes");
    m_plumes.draw(frame.cmd, pass, view, time, m_plume_items);
    profile.stage("Impacts");
    m_impacts.draw_plumes(frame.cmd, pass, view, m_impact_plumes);
    profile.stage("Comets");
    m_comets.draw(frame.cmd, pass, view, time, m_comet_items);
    profile.stage("Dust");
    m_dust.draw(frame.cmd, pass, view, static_cast<float>(kDustMinPx));
    profile.stage("GlowComposite");
    m_accretion_glow.composite(pass, targets.accretion_glow);
    profile.stage("Rings");
    m_rings.draw(frame.cmd, pass, view, m_ring_items);
    profile.stage("RingAuroras");
    m_auroras.draw(frame.cmd, pass, view, m_aurora_items, true);
    profile.stage("Belts");
    build_belt_items(sim, output_view, options);
    m_belts.draw(frame.cmd, pass, view, m_belt_items);
    profile.stage("PinwheelComposite");
    m_pinwheel.composite(pass, targets.pinwheel);
    profile.stage("NebulaComposite");
    m_nebula.composite(pass, targets.nebula);
    profile.stage("DiskComposite");
    m_disk.composite(frame.cmd, pass, targets.disk);
    profile.stage("KerrComposite");
    m_black_hole.composite(frame.cmd, pass, targets.black_hole);
    profile.stage("Jet");
    if (JetUniforms jet; jet_uniforms(sim, view, jet)) {
        m_jet.draw(frame.cmd, pass, jet);
    }
    profile.stage("NeutronStar");
    if (neutron_star >= 0) {
        draw_neutron_star(frame.cmd, pass, sim, view, neutron_star, neutron_star_blend, options.star_brightness);
    }
    profile.stage("Stars");
    draw_stars(frame.cmd, pass, sim, output_view, neutron_star, neutron_star_blend);
    // The donor's halo is part of the background seen through the disk.
    profile.stage("AccretionPlumes");
    m_plumes.draw(frame.cmd, pass, view, time, m_accretion_items);
    profile.stage("Beams");
    m_beams.draw(frame.cmd, pass, view, m_beam_items);
    profile.stage("HabitableZones");
    m_habitable_zones.draw(frame.cmd, pass, view, m_zone_items, kHabitableZoneConservative, kHabitableZoneOptimistic);
    profile.stage("OrbitLines");
    m_orbits.draw(frame.cmd, pass, view, options.line_width);
    profile.stop();
    SDL_EndGPURenderPass(pass);

    profile.stage("Post");
    m_post.run(frame.cmd, targets, frame.width, frame.height, frame.swapchain, options.post,
               static_cast<float>(sim.fade()));
    profile.finish(frame.width, frame.height);
}

} // namespace astraxis
