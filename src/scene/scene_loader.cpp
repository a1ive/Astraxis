#include "scene/scene_loader.hpp"

#include "core/color.hpp"
#include "core/math.hpp"
#include "core/time.hpp"
#include "ephem/coast.hpp"
#include "ephem/element_table.hpp"
#include "ephem/ephemeris.hpp"
#include "ephem/jpl_approx_planet.hpp"
#include "ephem/kepler.hpp"
#include "ephem/kerr_null.hpp"
#include "ephem/kerr_orbit.hpp"
#include "ephem/mean_element_orbit.hpp"
#include "ephem/nbody.hpp"
#include "ephem/post_keplerian.hpp"
#include "ephem/visual_orbit.hpp"
#include "scene/light_curve.hpp"
#include "scene/pulsar.hpp"

#include <glm/vector_relational.hpp>
#include <toml++/toml.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <optional>
#include <sstream>
#include <unordered_map>

namespace astraxis {

namespace {

// Samples of a ring profile rasterized from bands (Jupiter's: ~23 km each, Uranus': ~1.2 km).
constexpr int kBandProfileSamples = 8192;

// A body's motion relative to a sibling (both relative to the same parent), or
// as it is without one; sampled at the body's own times. Neither is owned.
class RelativeMotion final : public MotionSource {
public:
    RelativeMotion(const MotionSource& body, const MotionSource* sibling)
        : m_body(body)
        , m_sibling(sibling)
    {
    }
    State eval(double t_tdb) const override
    {
        State s = m_body.eval(t_tdb);
        if (m_sibling) {
            const State o = m_sibling->eval(t_tdb);
            s.position -= o.position;
            s.velocity -= o.velocity;
        }
        return s;
    }
    bool valid_at(double t_tdb) const override
    {
        return m_body.valid_at(t_tdb) && (!m_sibling || m_sibling->valid_at(t_tdb));
    }
    void history_times(double t0, double t1, int max_points, std::vector<double>& out) const override
    {
        m_body.history_times(t0, t1, max_points, out);
    }

private:
    const MotionSource& m_body;
    const MotionSource* m_sibling;
};

// Thrown on schema errors; caught at the top level and turned into a message.
struct SchemaError {
    std::string message;
};

[[noreturn]] void fail(const std::string& context, const std::string& what)
{
    throw SchemaError{context + ": " + what};
}

double get_double(const toml::table& t, std::string_view key, const std::string& ctx)
{
    const auto v = t[key].value<double>();
    if (!v) {
        fail(ctx, "missing or non-numeric '" + std::string(key) + "'");
    }
    return *v;
}

double get_double_or(const toml::table& t, std::string_view key, double fallback)
{
    return t[key].value<double>().value_or(fallback);
}

std::string get_string(const toml::table& t, std::string_view key, const std::string& ctx)
{
    const auto v = t[key].value<std::string>();
    if (!v) {
        fail(ctx, "missing or non-string '" + std::string(key) + "'");
    }
    return *v;
}

std::string get_string_or(const toml::table& t, std::string_view key, const std::string& fallback)
{
    return t[key].value<std::string>().value_or(fallback);
}

// Numeric array with between min_n and n elements.
void get_array(const toml::table& t, std::string_view key, const std::string& ctx, double* out, size_t min_n,
               size_t n)
{
    const toml::array* arr = t[key].as_array();
    if (!arr || arr->size() < min_n || arr->size() > n) {
        fail(ctx, "'" + std::string(key) + "' must be an array of " + std::to_string(min_n) +
                      (min_n == n ? "" : "-" + std::to_string(n)) + " numbers");
    }
    for (size_t i = 0; i < arr->size(); ++i) {
        const auto v = (*arr)[i].value<double>();
        if (!v) {
            fail(ctx, "'" + std::string(key) + "' contains a non-number");
        }
        out[i] = *v;
    }
}

// A number (the same for all channels) or an [r, g, b] array.
glm::dvec3 get_rgb_or(const toml::table& t, std::string_view key, const std::string& ctx, glm::dvec3 fallback)
{
    if (const auto v = t[key].value<double>()) {
        return glm::dvec3(*v);
    }
    if (!t.contains(key)) {
        return fallback;
    }
    double rgb[3];
    get_array(t, key, ctx, rgb, 3, 3);
    return glm::dvec3(rgb[0], rgb[1], rgb[2]);
}

TrailMode parse_trail_mode(const std::string& name, const std::string& ctx)
{
    if (name == "orbit") {
        return TrailMode::Orbit;
    }
    if (name == "history") {
        return TrailMode::History;
    }
    if (name == "none") {
        return TrailMode::None;
    }
    fail(ctx, "trail must be \"orbit\", \"history\" or \"none\"");
}

// [bodies.atmosphere]: optical depths at 550 nm, scaled to the display
// channels as lambda^-4 (gas) and lambda^-haze_angstrom (haze).
Atmosphere parse_atmosphere(const toml::table& t, const std::string& ctx)
{
    Atmosphere a;
    a.enabled = true;
    a.height_km = get_double(t, "height_km", ctx);
    a.deck_altitude_km = get_double_or(t, "deck_altitude_km", 0.0);
    const double rayleigh = get_double_or(t, "rayleigh_depth", 0.0);
    const double haze = get_double_or(t, "haze_depth", 0.0);
    const double angstrom = get_double_or(t, "haze_angstrom", 0.0);
    for (int c = 0; c < 3; ++c) {
        const double x = kChannelWavelengthsNm[c] / 550.0;
        a.rayleigh_depth[c] = rayleigh * std::pow(x, -4.0);
        a.haze_depth[c] = haze * std::pow(x, -angstrom);
    }
    a.rayleigh_scale_height_km = rayleigh > 0.0 ? get_double(t, "rayleigh_scale_height_km", ctx) : 1.0;
    a.haze_scale_height_km = haze > 0.0 ? get_double(t, "haze_scale_height_km", ctx) : 1.0;
    a.haze_albedo = get_rgb_or(t, "haze_albedo", ctx, glm::dvec3(1.0));
    a.haze_g = get_double_or(t, "haze_g", 0.0);
    a.gain = get_double_or(t, "gain", 1.0);
    a.refractivity = get_double_or(t, "refractivity", 0.0);
    a.refraction_gain = get_double_or(t, "refraction_gain", 1.0);
    if (!std::isfinite(a.refractivity) || a.refractivity < 0.0 ||
        !std::isfinite(a.refraction_gain) || a.refraction_gain < 0.0) {
        fail(ctx, "refractivity and refraction_gain must be finite and non-negative");
    }
    if (!(a.height_km > 0.0) || a.deck_altitude_km < 0.0 || rayleigh < 0.0 || haze < 0.0 ||
        !(a.rayleigh_scale_height_km > 0.0) || !(a.haze_scale_height_km > 0.0) || a.gain < 0.0) {
        fail(ctx, "height_km and scale heights must be positive; depths, deck_altitude_km and gain non-negative");
    }
    if (std::abs(a.haze_g) >= 1.0 || glm::any(glm::lessThan(a.haze_albedo, glm::dvec3(0.0))) ||
        glm::any(glm::greaterThan(a.haze_albedo, glm::dvec3(1.0)))) {
        fail(ctx, "|haze_g| must be < 1 and haze_albedo within 0..1");
    }
    return a;
}

double parse_event_time(const toml::table& t, const std::string& ctx, Calendar calendar);

// [[bodies.impacts]]
ImpactSite parse_impact(const toml::table& t, const std::string& ctx)
{
    ImpactSite site;
    site.name = get_string(t, "name", ctx);
    const std::string c = ctx + " impact '" + site.name + "'";
    const std::string klass = get_string(t, "class", c);
    if (klass == "1") {
        site.klass = ImpactClass::C1;
    } else if (klass == "2a") {
        site.klass = ImpactClass::C2a;
    } else if (klass == "2b") {
        site.klass = ImpactClass::C2b;
    } else if (klass == "2c") {
        site.klass = ImpactClass::C2c;
    } else if (klass == "3") {
        site.klass = ImpactClass::C3;
    } else if (klass == "4") {
        site.klass = ImpactClass::C4;
    } else {
        fail(c, "class must be \"1\", \"2a\", \"2b\", \"2c\", \"3\" or \"4\"");
    }
    site.t_tdb = parse_event_time(t, c, Calendar::Gregorian);
    site.lat_deg = get_double(t, "lat_deg", c);
    site.west_lon_deg = get_double(t, "west_lon_deg", c);
    site.flash_share = get_double_or(t, "flash_share", 0.0);
    return site;
}

// [[bodies.plumes]]
Plume parse_plume(const toml::table& t, const std::string& ctx)
{
    Plume p;
    p.name = get_string(t, "name", ctx);
    const std::string c = ctx + " plume '" + p.name + "'";
    const std::string type = get_string(t, "type", c);
    if (type == "umbrella") {
        p.type = Plume::Type::Umbrella;
    } else if (type == "jets") {
        p.type = Plume::Type::Jets;
    } else if (type == "geyser") {
        p.type = Plume::Type::Geyser;
    } else {
        fail(c, "type must be \"umbrella\", \"jets\" or \"geyser\"");
    }
    double ll[2];
    get_array(t, "lat_lon_deg", c, ll, 2, 2);
    p.lat_lon_deg = glm::dvec2(ll[0], ll[1]);
    p.height_km = get_double(t, "height_km", c);
    p.optical_depth = get_double(t, "optical_depth", c);
    p.albedo = get_rgb_or(t, "albedo", c, glm::dvec3(1.0));
    p.g = get_double_or(t, "g", 0.0);
    switch (p.type) {
    case Plume::Type::Umbrella:
        p.radius_km = get_double_or(t, "radius_km", 2.0 * p.height_km); // ballistic reach
        break;
    case Plume::Type::Jets:
        get_array(t, "end_lat_lon_deg", c, ll, 2, 2);
        p.end_lat_lon_deg = glm::dvec2(ll[0], ll[1]);
        p.count = static_cast<int>(get_double(t, "count", c));
        p.spread_deg = get_double(t, "spread_deg", c);
        if (p.count < 1 || p.count > kMaxPlumeJets || !(p.spread_deg > 0.0 && p.spread_deg < 60.0)) {
            fail(c, "count must be 1.." + std::to_string(kMaxPlumeJets) + " and spread_deg within (0, 60)");
        }
        break;
    case Plume::Type::Geyser:
        p.radius_km = get_double(t, "radius_km", c);
        p.tail_km = get_double(t, "tail_km", c);
        p.tail_azimuth_deg = get_double(t, "tail_azimuth_deg", c);
        break;
    }
    if (!(p.height_km > 0.0) || !(p.radius_km > 0.0) || p.optical_depth < 0.0 || p.tail_km < 0.0 ||
        std::abs(p.g) >= 1.0 || glm::any(glm::lessThan(p.albedo, glm::dvec3(0.0))) ||
        glm::any(glm::greaterThan(p.albedo, glm::dvec3(1.0)))) {
        fail(c, "height and radius must be positive, optical_depth and tail_km non-negative, |g| < 1 and "
                "albedo within 0..1");
    }
    return p;
}

// The solar wind of a body's [magnetosphere] table or of one entry of an event's list:
// what the table sets, the rest from `fallback`. standoff_radii stands for the pressure
// where the model is a pressure balance.
SolarWind parse_solar_wind(const toml::table& t, const BodyMagnetosphere& model, SolarWind fallback,
                           const std::string& ctx)
{
    SolarWind wind = fallback;
    if (const auto v = t["pressure_npa"].value<double>()) wind.pressure_npa = *v;
    if (const auto v = t["bz_nt"].value<double>()) wind.bz_nt = *v;
    if (const auto v = t["wind_speed_km_s"].value<double>()) wind.speed_km_s = *v;
    if (const auto radii = t["standoff_radii"].value<double>()) {
        if ((model.model == MagnetosphereModel::Heliosphere || model.model == MagnetosphereModel::PowerLaw) && *radii > 0.0) {
            wind.standoff_radii = *radii;
        } else if (model.model != MagnetosphereModel::PressureBalance || t.contains("pressure_npa") || !(*radii > 1.0)) {
            fail(ctx, "standoff_radii (above 1) is for the pressure_balance model, instead of pressure_npa, "
                      "or for the heliosphere");
        } else {
            wind.pressure_npa = model.pressure_for_standoff(*radii);
        }
    }
    if (const auto radii = t["shock_radii"].value<double>()) {
        if ((model.model != MagnetosphereModel::Heliosphere && model.model != MagnetosphereModel::PowerLaw) ||
            !(*radii > 0.0)) {
            fail(ctx, "shock_radii is for the heliosphere and power_law models");
        }
        wind.shock_radii = *radii;
    }
    if (!(wind.pressure_npa > 0.0) || !(wind.speed_km_s > 0.0) || !std::isfinite(wind.bz_nt)) {
        fail(ctx, "pressure_npa and wind_speed_km_s must be positive");
    }
    return wind;
}

glm::vec3 parse_color(const toml::table& t, std::string_view key, const std::string& ctx, glm::vec3 fallback)
{
    const auto v = t[key].value<std::string>();
    if (!v) {
        return fallback;
    }
    const std::string& s = *v;
    if (s.size() != 7 || s[0] != '#') {
        fail(ctx, "'" + std::string(key) + "' must be \"#rrggbb\"");
    }
    char* end = nullptr;
    const unsigned long rgb = std::strtoul(s.c_str() + 1, &end, 16);
    if (*end != '\0') {
        fail(ctx, "'" + std::string(key) + "' must be \"#rrggbb\"");
    }
    return glm::vec3(static_cast<float>((rgb >> 16) & 0xff), static_cast<float>((rgb >> 8) & 0xff),
                     static_cast<float>(rgb & 0xff)) /
           255.0f;
}

double parse_time(const toml::table& t, std::string_view key, const std::string& ctx,
                  Calendar calendar = Calendar::Gregorian)
{
    const std::string text = get_string(t, key, ctx);
    double t_tdb = 0.0;
    if (!parse_date(text.c_str(), calendar, &t_tdb)) {
        fail(ctx, "'" + std::string(key) + "' must be " +
                      (calendar == Calendar::Kerbin ? "\"Year Y, Day D[, HH:MM[:SS]]\""
                                                    : "\"YYYY-MM-DD[ HH:MM[:SS]]\" (UTC)"));
    }
    return t_tdb;
}

// Campbell elements on the sky. Size: a_au, or a_arcsec with parallax_mas, or
// a_mas with distance_pc, or (when the total `gm` is known) period_days through
// Kepler's third law. Epoch of periastron as a Julian year (t_peri_year) or a
// Julian date (t_peri_jd_tdb).
VisualOrbit parse_visual_orbit(const toml::table& t, const std::string& ctx, double gm = 0.0)
{
    VisualOrbit o;
    if (gm > 0.0 && t.contains("period_days")) {
        const double n = kTwoPi / (get_double(t, "period_days", ctx) * kSecondsPerDay);
        o.a_km = std::cbrt(gm / (n * n));
    } else if (t.contains("a_au")) {
        o.a_km = get_double(t, "a_au", ctx) * kAuKm;
    } else if (t.contains("a_arcsec")) {
        o.a_km = get_double(t, "a_arcsec", ctx) / (get_double(t, "parallax_mas", ctx) / 1000.0) * kAuKm;
    } else if (t.contains("a_mas")) {
        o.a_km = get_double(t, "a_mas", ctx) / 1000.0 * get_double(t, "distance_pc", ctx) * kAuKm;
    } else {
        fail(ctx, "needs a_au, a_arcsec + parallax_mas, or a_mas + distance_pc");
    }
    o.e = get_double(t, "e", ctx);
    o.i_deg = get_double(t, "i_deg", ctx);
    o.node_deg = get_double(t, "node_deg", ctx);
    o.arg_peri_deg = get_double(t, "arg_peri_deg", ctx);
    o.t_peri_tdb = t.contains("t_peri_jd_tdb") ? (get_double(t, "t_peri_jd_tdb", ctx) - kJ2000Jd) * kSecondsPerDay
                                               : tdb_from_julian_year(get_double(t, "t_peri_year", ctx));
    double sky[2];
    get_array(t, "sky_ra_dec_deg", ctx, sky, 2, 2);
    o.ra_deg = sky[0];
    o.dec_deg = sky[1];
    if (o.e < 0.0 || o.e >= 1.0 || o.a_km <= 0.0) {
        fail(ctx, "invalid elements (need 0 <= e < 1, a > 0)");
    }
    return o;
}

// Transit-timing elements (see TransitOrbit). The eccentricity is given either
// as e and arg_peri_deg or as the fitted e_cos_w and e_sin_w.
TransitOrbit parse_transit_orbit(const toml::table& t, const std::string& ctx)
{
    TransitOrbit o;
    o.period_days = get_double(t, "period_days", ctx);
    o.t_transit_tdb = (get_double(t, "t_transit_bjd_tdb", ctx) - kJ2000Jd) * kSecondsPerDay;
    if (t.contains("e_cos_w")) {
        const double ec = get_double(t, "e_cos_w", ctx);
        const double es = get_double(t, "e_sin_w", ctx);
        o.e = std::hypot(ec, es);
        o.arg_peri_deg = std::atan2(es, ec) * kRadToDeg;
    } else {
        o.e = get_double(t, "e", ctx);
        o.arg_peri_deg = get_double(t, "arg_peri_deg", ctx);
    }
    o.i_deg = get_double(t, "i_deg", ctx);
    o.node_deg = get_double_or(t, "node_deg", 0.0);
    o.transit_u_deg = get_double(t, "transit_u_deg", ctx); // required: conventions differ between codes
    double sky[2];
    get_array(t, "sky_ra_dec_deg", ctx, sky, 2, 2);
    o.ra_deg = sky[0];
    o.dec_deg = sky[1];
    if (o.e < 0.0 || o.e >= 1.0 || o.period_days <= 0.0) {
        fail(ctx, "invalid elements (need 0 <= e < 1, period > 0)");
    }
    return o;
}

// Event times: "time" (UTC, or in the scene's calendar) or "time_tdb" (TDB, e.g. straight
// from the bake tool).
double parse_event_time(const toml::table& t, const std::string& ctx, Calendar calendar)
{
    if (t.contains("time_tdb")) {
        const std::string text = get_string(t, "time_tdb", ctx);
        CalendarDateTime c;
        const int fields = std::sscanf(text.c_str(), "%d-%d-%d %d:%d:%d", &c.year, &c.month, &c.day, &c.hour,
                                       &c.minute, &c.second);
        if (fields != 3 && fields != 5 && fields != 6) {
            fail(ctx, "'time_tdb' must be \"YYYY-MM-DD[ HH:MM[:SS]]\"");
        }
        return (jd_from_calendar(c) - kJ2000Jd) * kSecondsPerDay;
    }
    return parse_time(t, "time", ctx, calendar);
}

class Loader {
public:
    explicit Loader(std::filesystem::path asset_root)
        : m_asset_root(std::move(asset_root))
    {
    }

    void parse(const toml::table& root, Scene& out);

private:
    // A body's table with its template applied; nothing when it has no template.
    std::optional<toml::table> resolve_body(const toml::table& body, std::string& ctx);
    const toml::table& load_body_template(const std::string& file, const std::string& ctx);
    std::unique_ptr<MotionSource> parse_motion(const toml::table& t, const std::string& ctx, const Body* parent);
    void parse_nbody(const toml::table& t, Scene& out);
    void load_pulsation_table(const std::string& file, const std::string& ctx, Pulsation& out);
    void parse_event_ghost(const toml::table* t, const std::string& ctx, int event, SceneEvent& e, Scene& out);
    void parse_orbit_snapshots(const toml::table* t, const std::string& ctx, OrbitSnapshots& s, const Scene& out);
    std::shared_ptr<const EphemerisTable> load_table(const std::string& file, const std::string& ctx);
    void load_ring_profile(const std::string& file, const std::string& ctx, RingSystem& rings) const;
    void load_boulders(const std::string& file, BoulderSwarm& swarm) const;
    void load_belt(const std::string& file, const std::string& ctx, SceneBelt& belt) const;
    std::shared_ptr<const SpinTable> load_spin_table(const std::string& file, const std::string& ctx) const;
    int body_ref(const Scene& scene, const toml::table& t, std::string_view key, const std::string& ctx,
                 bool allow_sun) const;
    void parse_disk(const toml::table& t, Scene& out) const;
    glm::dvec3 parse_up(const Scene& scene, const std::string& up, const std::string& ctx, double t_tdb) const;

    std::filesystem::path m_asset_root;
    Scene* m_scene = nullptr; // the scene being parsed
    std::map<std::string, std::shared_ptr<const EphemerisTable>> m_tables;
    std::map<std::string, toml::table> m_templates; // validated body templates
    std::vector<int> m_nbody_bodies; // bodies whose motion comes from [nbody]
    std::vector<std::pair<int, std::string>> m_pulsar_axes; // pulsar, body defining its spin or precession axis
    // A star's dipole from Zeeman-Doppler imaging ([bodies.magnetic_field.dipole]), placed once
    // the bodies exist: it needs the direction to the observer at the published phase.
    struct ZdiDipole {
        int body = -1;
        double polar_g = 0.0, tilt_deg = 0.0, phase = 0.0, phase_zero_jd = 0.0, period_days = 0.0;
        bool visible_pole_positive = true;
    };
    std::vector<ZdiDipole> m_zdi_dipoles;
    // A coronal loop toward the companion ([bodies.magnetic_field.companion_loop]), placed once
    // the stars are built: a Roche star's surface and its turning with the orbit come then.
    struct CompanionLoop {
        int body = -1;
        double polar_g = 0.0, l_min = 0.0, l_max = 0.0;
    };
    std::vector<CompanionLoop> m_companion_loops;
    struct RocheSpec {
        int body = -1;
        std::string companion;
        double gravity_darkening = 0.0;
        double albedo = 0.0;
    };
    std::vector<RocheSpec> m_roche_stars; // built once every body is loaded
    void build_roche_star(const RocheSpec& spec, Scene& out) const;
    void parse_accretion_disk(const toml::table& t, const std::string& ctx, Body& body);
    std::vector<std::pair<int, std::string>> m_accretion_companions;
    int m_current_body = -1;
};

// A field of a body template: the node types its parser accepts (an integer passes for
// a float) and, for a table or an array of tables, the fields of each table.
struct TemplateField {
    std::vector<toml::node_type> types;
    const std::map<std::string_view, TemplateField>* fields = nullptr;
};
using TemplateFields = std::map<std::string_view, TemplateField>;

void validate_template_table(const toml::table& table, const TemplateFields& allowed, const std::string& ctx,
                             std::string_view where)
{
    for (const auto& [key, value] : table) {
        const std::string name(key.str());
        const auto it = allowed.find(name);
        if (it == allowed.end()) {
            fail(ctx, "field '" + name + "' is not allowed in " + std::string(where));
        }
        const auto accepts = [&value = value](toml::node_type type) {
            return value.type() == type || (type == toml::node_type::floating_point && value.is_number());
        };
        if (std::none_of(it->second.types.begin(), it->second.types.end(), accepts)) {
            fail(ctx, "wrong type for '" + name + "' in " + std::string(where));
        }
        if (!it->second.fields) {
            continue;
        }
        if (const toml::table* child = value.as_table()) {
            validate_template_table(*child, *it->second.fields, ctx + " " + name, where);
        } else {
            for (const toml::node& element : *value.as_array()) {
                if (!element.is_table()) {
                    fail(ctx, "'" + name + "' must be an array of tables in " + std::string(where));
                }
                validate_template_table(*element.as_table(), *it->second.fields, ctx + " " + name, where);
            }
        }
    }
}

// A black hole's jet ([bodies.jet], ephem/jet.hpp), once its spin axis is known: the
// knots' projected distances (arcsec) are deprojected along the axis' side toward the
// Earth (the approaching jet).
JetParams parse_jet(const toml::table& t, const std::string& ctx, const Body& hole)
{
    JetParams p;
    double place[2];
    get_array(t, "ra_dec_deg", ctx, place, 2, 2);
    p.ra_deg = place[0];
    p.dec_deg = place[1];
    p.distance_pc = get_double(t, "distance_pc", ctx);
    p.parabola_k_m = get_double_or(t, "parabola_k_m", p.parabola_k_m);
    p.cone_slope = get_double_or(t, "cone_slope", p.cone_slope);
    p.lorentz_unity_m = get_double_or(t, "lorentz_unity_m", p.lorentz_unity_m);
    p.lorentz_index = get_double_or(t, "lorentz_index", p.lorentz_index);
    p.gamma_beta_min = get_double_or(t, "gamma_beta_min", p.gamma_beta_min);
    p.accel_end_m = get_double_or(t, "accel_end_m", p.accel_end_m);
    p.decel_index = get_double_or(t, "decel_index", p.decel_index);
    p.spectral_index = get_double_or(t, "spectral_index", p.spectral_index);
    p.base_m = get_double_or(t, "base_m", p.base_m);
    p.display_gain = get_double_or(t, "display_gain", p.display_gain);
    if (!(p.distance_pc > 0.0 && p.parabola_k_m > 0.0 && p.cone_slope >= 0.0 && p.lorentz_unity_m > 0.0 &&
          p.gamma_beta_min > 0.0 && p.accel_end_m > 0.0 && p.spectral_index > 0.0 && p.base_m > 0.0 &&
          p.display_gain > 0.0)) {
        fail(ctx, "distance_pc, parabola_k_m, lorentz_unity_m, gamma_beta_min, accel_end_m, spectral_index, base_m "
                  "and display_gain must be positive, cone_slope not negative");
    }

    const SkyAxes sky = sky_axes(p.ra_deg, p.dec_deg);
    const double cos_theta = std::abs(glm::dot(hole.pole, sky.toward_observer));
    const double sin_theta = std::sqrt(std::max(1.0 - cos_theta * cos_theta, 0.0));
    if (sin_theta < 0.01) {
        fail(ctx, "the jet points at the Earth: its knots cannot be deprojected");
    }
    const double m_km = hole.gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
    const double m_per_arcsec = kDegToRad / 3600.0 * p.distance_pc * kParsecKm / sin_theta / m_km;
    const double length_arcsec = get_double(t, "length_arcsec", ctx);
    p.length_m = length_arcsec * m_per_arcsec;
    if (!(p.length_m > 10.0 * p.base_m)) {
        fail(ctx, "length_arcsec is too short");
    }
    const double sky_m_per_arcsec = m_per_arcsec * sin_theta;
    double last_year = 0.0;
    if (const toml::table* ast = t["astrometry"].as_table()) {
        double span[2];
        get_array(*ast, "years", ctx, span, 2, 2);
        if (!(span[0] < span[1])) {
            fail(ctx, "astrometry years must increase");
        }
        p.astrometry.first_year = span[0];
        p.astrometry.last_year = span[1];
        last_year = span[1];
        p.astrometry.velocity_year = get_double(*ast, "velocity_year", ctx);
        const double pa = get_double(*ast, "pa_deg", ctx) * kDegToRad;
        const glm::dvec3 along_sky = std::cos(pa) * sky.north + std::sin(pa) * sky.east;
        p.astrometry.along_m = along_sky * sky_m_per_arcsec + sky.toward_observer * (cos_theta * m_per_arcsec);
        p.astrometry.across_m = (-std::sin(pa) * sky.north + std::cos(pa) * sky.east) * sky_m_per_arcsec;
    }
    size_t feature_count = 0;
    if (const toml::array* knots = t["knots"].as_array()) {
        for (const toml::node& node : *knots) {
            const toml::table* kt = node.as_table();
            const std::string kctx = ctx + " knots";
            if (!kt) {
                fail(kctx, "must be tables");
            }
            JetKnot k;
            k.name = get_string(*kt, "name", kctx);
            double range[2];
            get_array(*kt, "arcsec", kctx, range, 2, 2);
            k.start_m = range[0] * m_per_arcsec;
            k.end_m = range[1] * m_per_arcsec;
            k.flux = get_double(*kt, "flux", kctx);
            if (!(range[1] > range[0] && range[0] > 0.0 && k.flux > 0.0) ||
                (!p.knots.empty() && range[0] <= p.knots.back().start_m / m_per_arcsec)) {
                fail(kctx, "'" + k.name + "': arcsec must be an increasing range beyond the previous knot's start, "
                                           "flux positive");
            }
            if (kt->contains("features")) {
                const auto* features = (*kt)["features"].as_array();
                if (!features || features->empty() || !t["astrometry"].is_table()) {
                    fail(kctx, "features require jet astrometry and a nonempty array");
                }
                feature_count += features->size();
                k.feature_fraction = get_double(*kt, "feature_fraction", kctx);
                k.feature_radius_m = get_double(*kt, "feature_radius_arcsec", kctx) * sky_m_per_arcsec;
                if (feature_count > kMaxJetFeatures) {
                    fail(kctx, "at most " + std::to_string(kMaxJetFeatures) + " compact features per jet");
                }
                if (!(k.feature_fraction > 0.0 && k.feature_fraction <= 1.0 && k.feature_radius_m > 0.0)) {
                    fail(kctx, "feature_fraction must be in (0, 1] and feature_radius_arcsec positive");
                }
                const auto read_pair = [&](const toml::table& ft, std::string_view key) {
                    double v[2];
                    get_array(ft, key, kctx, v, 2, 2);
                    if (!(std::isfinite(v[0]) && std::isfinite(v[1]))) {
                        fail(kctx, std::string(key) + " must be finite");
                    }
                    return glm::dvec2(v[0], v[1]);
                };
                for (const auto& item : *features) {
                    const auto* ft = item.as_table();
                    if (!ft) {
                        fail(kctx, "each feature must be a table");
                    }
                    JetFeature f;
                    f.name = get_string(*ft, "name", kctx);
                    f.weight = get_double_or(*ft, "weight", 1.0);
                    if (!(std::isfinite(f.weight) && f.weight > 0.0)) {
                        fail(kctx, "feature weight must be finite and positive");
                    }
                    f.offset_arcsec = read_pair(*ft, "xy_arcsec");
                    f.motion_mas_yr = read_pair(*ft, "mu_mas_yr");
                    if (ft->contains("acc_mas_yr2")) {
                        f.acceleration_mas_yr2 = read_pair(*ft, "acc_mas_yr2");
                    }
                    f.first_year = get_double_or(*ft, "first_year", p.astrometry.first_year);
                    f.last_year = get_double_or(*ft, "last_year", last_year);
                    if (!(f.first_year >= p.astrometry.first_year && f.first_year < f.last_year &&
                          f.last_year <= last_year)) {
                        fail(kctx, "feature first_year and last_year must increase within the astrometric interval");
                    }
                    k.features.push_back(std::move(f));
                }
            }
            p.knots.push_back(std::move(k));
        }
        if (p.knots.size() > static_cast<size_t>(kMaxJetKnots)) {
            fail(ctx, "at most " + std::to_string(kMaxJetKnots) + " knots");
        }
    }
    // The approaching ridge passes through each knot's peaks: their weighted mean
    // transverse offset at the knot's middle, linear in between, from 0 at the base.
    for (const JetKnot& k : p.knots) {
        double weight = 0.0, offset = 0.0;
        for (const JetFeature& f : k.features) {
            weight += f.weight;
            offset += f.weight * f.offset_arcsec.y;
        }
        if (weight > 0.0) {
            if (p.ridge.empty() && offset != 0.0) {
                p.ridge.emplace_back(p.base_m, 0.0);
            }
            p.ridge.emplace_back(0.5 * (k.start_m + k.end_m), offset / weight);
        }
    }
    if (const toml::table* pr = t["precession"].as_table()) {
        const std::string pctx = ctx + " precession";
        p.precesses = true;
        p.precession.t0_year = get_double(*pr, "t0_year", pctx);
        p.precession.omega_rad_per_year = get_double(*pr, "omega_rad_per_year", pctx);
        p.precession.half_angle_deg = get_double(*pr, "half_angle_deg", pctx);
        get_array(*pr, "tilt_m", pctx, p.precession.tilt_m, 4, 4);
        const double* m = p.precession.tilt_m;
        if (!(m[0] > 0.0 && m[1] > m[0] && m[2] >= m[1] && m[3] > m[2]) || !(p.precession.half_angle_deg > 0.0 &&
                                                                              p.precession.half_angle_deg < 30.0)) {
            fail(pctx, "tilt_m must be four increasing heights, half_angle_deg within (0, 30)");
        }
    }
    prepare_jet(p, std::acos(cos_theta));
    return p;
}

// Templates contain properties that can be evaluated without scene body references.
// Keep the accepted keys explicit so a misspelling cannot silently inherit a default.
// `where` says who wrote the table: the template, or the scene overriding its properties.
void validate_body_template(const toml::table& t, const std::string& ctx, std::string_view where)
{
    using Type = toml::node_type;
    static const TemplateField number{{Type::floating_point}, nullptr};
    static const TemplateField text{{Type::string}, nullptr};
    static const TemplateField boolean{{Type::boolean}, nullptr};
    static const TemplateField list{{Type::array}, nullptr};
    static const TemplateField rgb{{Type::floating_point, Type::array}, nullptr}; // one value or [r, g, b]
    static const TemplateFields zdi_dipole = {
        {"polar_g", number}, {"tilt_deg", number}, {"phase", number}, {"phase_zero_jd", number},
        {"period_days", number}, {"visible_pole", text},
    };
    static const TemplateFields companion_loop = {{"polar_g", number}, {"l_range", list}};
    static const TemplateFields spin_sky = {{"ra_dec_deg", list}, {"node_deg", number}, {"i_deg", number}};
    static const TemplateFields free_precession = {
        {"nutation_deg", number}, {"precession_period_days", number}, {"spin_period_days", number},
        {"epoch", text}, {"phases_deg", list},
    };
    static const TemplateFields atmosphere = {
        {"height_km", number}, {"deck_altitude_km", number}, {"rayleigh_depth", number},
        {"rayleigh_scale_height_km", number}, {"haze_depth", number}, {"haze_scale_height_km", number},
        {"haze_angstrom", number}, {"haze_albedo", rgb}, {"haze_g", number}, {"gain", number},
        {"refractivity", number}, {"refraction_gain", number},
    };
    static const TemplateFields night_lights = {{"texture", text}, {"color", text}, {"gain", number}};
    static const TemplateFields relief = {{"texture", text}, {"exaggeration", number}};
    static const TemplateFields sea = {{"wind_m_s", number}, {"refractive_index", number}};
    static const TemplateFields clouds = {{"texture", text}, {"albedo", number},
                                          {"tropical_drift_deg_per_day", number},
                                          {"midlatitude_drift_deg_per_day", number}};
    static const TemplateFields aurora = {{"kp", text}, {"jovian_oval", text}, {"footprints", text}, {"flux_tubes", text},
                                          {"saturn_oval", boolean}, {"ganymede_map", text}, {"uranus_map", text},
                                          {"neptune_map", text}, {"europa_visible", boolean},
                                          {"io_visible", boolean}, {"callisto_visible", boolean}, {"mars_visible", boolean}};
    static const TemplateField integer{{Type::integer}, nullptr};
    static const TemplateFields magnetic_field = {
        {"coefficients", text}, {"coefficients_by_year", text}, {"reference_radius_km", number}, {"flip_pole", boolean},
        {"longitude_offset_deg", number}, {"prime_meridian_deg", list}, {"l_shells", list},
        {"open_latitudes_deg", list}, {"parent_field", boolean},
        {"lines_per_shell", integer}, {"max_radius", number}, {"color", text},
        {"synoptic", text}, {"source_surface", number}, {"surface_seeds", integer},
        {"outward_color", text}, {"inward_color", text}, {"dipole", {{Type::table}, &zdi_dipole}},
        {"companion_loop", {{Type::table}, &companion_loop}},
    };
    static const TemplateFields magnetic_map = {{"surface", text}, {"deep", text}, {"crust", text}};
    static const TemplateFields magnetosphere = {
        {"model", text}, {"radius_km", number}, {"pressure_npa", number}, {"bz_nt", number},
        {"wind_speed_km_s", number}, {"standoff_radii", number}, {"aberration", boolean}, {"tail_radii", number},
        {"surface_field_nt", number}, {"compressibility", number}, {"flaring", number},
        {"flare_end_radii", number}, {"shock_standoff_ratio", number}, {"shock_eccentricity", number},
        {"color", text}, {"shock_color", text}, {"nose_ecliptic_deg", list},
        {"standoff_at_1npa", number}, {"flaring_slope", number}, {"shock_at_1npa", number},
        {"shock_compressibility", number}, {"shock_focus_radii", number}, {"center_offset_radii", list},
        {"solar_wind", text}, {"boundaries", text}, {"standoff_scale", number}, {"shock_scale", number},
    };
    static const TemplateFields rotor = {{"shape", text}, {"period_s", number}};
    static const TemplateFields shape_after = {{"shape", text}, {"time", text}, {"time_tdb", text}};
    static const TemplateFields ring_band = {
        {"name", text}, {"inner_km", number}, {"outer_km", number}, {"optical_depth", number},
        {"thickness_km", number}, {"inner_ae_km", number}, {"outer_ae_km", number}, {"peri_deg", number},
        {"peri_rate_deg_per_day", number}, {"a_sin_i_km", number}, {"node_deg", number},
        {"node_rate_deg_per_day", number}, {"display_gain", number}, {"arc_length_deg", number}, {"arc_center_deg", number},
        {"arc_rate_deg_per_day", number}, {"fade_out", list}, {"fade_in", list},
    };
    static const TemplateFields rings = {
        {"color", text}, {"gain", number}, {"phase_g", number}, {"profile", text},
        {"bands", {{Type::array}, &ring_band}}, {"epoch", text}, {"epoch_jd_tdb", number},
    };
    static const TemplateFields plume = {
        {"name", text}, {"type", text}, {"lat_lon_deg", list}, {"height_km", number},
        {"optical_depth", number}, {"albedo", rgb}, {"g", number}, {"radius_km", number},
        {"end_lat_lon_deg", list}, {"count", number}, {"spread_deg", number}, {"tail_km", number},
        {"tail_azimuth_deg", number},
    };
    static const TemplateFields impact = {
        {"name", text}, {"class", text}, {"time_tdb", text}, {"lat_deg", number}, {"west_lon_deg", number},
        {"flash_share", number},
    };
    static const TemplateFields dark_spot = {
        {"name", text}, {"years", list}, {"planetographic_lat_deg", list}, {"east_west_km", list},
        {"north_south_km", list}, {"contrast_blue", list}, {"contrast_green", list},
        {"red_share", number}, {"display_gain", number}, {"anchor", text}, {"anchor_east_lon_deg", number},
        {"drift_m_s", number}, {"fade_in", list}, {"fade_out", list},
    };
    static const TemplateFields fields = {
        {"kind", text}, {"radii_km", list}, {"body_gm_km3_s2", number}, {"gravity_radius_km", number},
        {"neutron_star", boolean},
        {"zonal_harmonics", list}, {"spin", number}, {"temperature_k", number}, {"luminosity_solar", number},
        {"pole_ra_dec_deg", list}, {"prime_meridian_deg", list}, {"pole_rate_deg_per_century", list},
        {"spin_sky", {{Type::table}, &spin_sky}}, {"nut_prec_angles", list}, {"nut_prec_ra", list}, {"nut_prec_dec", list}, {"nut_prec_pm", list},
        {"spin_table", text}, {"point_at", text}, {"fill_light", number}, {"color", text}, {"style", text},
        {"shape", text}, {"texture", text},
        {"texture_left_lon_deg", number}, {"texture_lon_direction", text},
        {"free_precession", {{Type::table}, &free_precession}}, {"atmosphere", {{Type::table}, &atmosphere}},
        {"night_lights", {{Type::table}, &night_lights}}, {"aurora", {{Type::table}, &aurora}},
        {"relief", {{Type::table}, &relief}}, {"sea", {{Type::table}, &sea}},
        {"clouds", {{Type::table}, &clouds}},
        {"magnetic_field", {{Type::table}, &magnetic_field}}, {"magnetic_map", {{Type::table}, &magnetic_map}},
        {"magnetosphere", {{Type::table}, &magnetosphere}},
        {"rotor", {{Type::table}, &rotor}}, {"shape_after", {{Type::table}, &shape_after}},
        {"rings", {{Type::table}, &rings}},
        {"plumes", {{Type::array}, &plume}}, {"impacts", {{Type::array}, &impact}},
        {"dark_spots", {{Type::array}, &dark_spot}},
    };
    // nut_prec terms may use an ancestor's nut_prec_angles (a moon those of its planet, as
    // in the PCK); the body loader checks that there are enough of them.
    validate_template_table(t, fields, ctx, where);
}

// Tables merge by key; arrays (including arrays of tables) and scalars replace.
void overlay_body(toml::table& target, const toml::table& source)
{
    for (const auto& [key, value] : source) {
        toml::table* child = target[key].as_table();
        if (child && value.is_table()) {
            overlay_body(*child, *value.as_table());
        } else {
            target.insert_or_assign(key, value);
        }
    }
}

const toml::table& Loader::load_body_template(const std::string& file, const std::string& ctx)
{
    if (const auto it = m_templates.find(file); it != m_templates.end()) {
        return it->second;
    }
    const std::filesystem::path relative(file);
    if (file.empty() || relative.has_root_path() || file.find_first_of("\\:") != std::string::npos ||
        std::any_of(relative.begin(), relative.end(), [](const auto& part) { return part == ".."; })) {
        fail(ctx, "path must be relative to assets, using '/' and no '..'");
    }
    if (m_asset_root.empty()) {
        fail(ctx, "needs an asset_root");
    }
    toml::table properties;
    try {
        properties = toml::parse_file((m_asset_root / relative).string());
    } catch (const toml::parse_error& e) {
        fail(ctx, std::to_string(e.source().begin.line) + ": " + std::string(e.description()));
    }
    validate_body_template(properties, ctx, "a body template");
    return m_templates.emplace(file, std::move(properties)).first->second;
}

std::optional<toml::table> Loader::resolve_body(const toml::table& body, std::string& ctx)
{
    if (!body.contains("template")) {
        if (body.contains("unset")) {
            fail(ctx, "unset needs a body template");
        }
        return std::nullopt;
    }
    const std::string file = get_string(body, "template", ctx);
    ctx += " template '" + file + "'";
    const toml::table& base = load_body_template(file, ctx);
    toml::table merged = base;
    if (const toml::node* unset = body.get("unset")) {
        const toml::array* keys = unset->as_array();
        if (!keys) {
            fail(ctx, "unset must be an array of top-level template field names");
        }
        for (const toml::node& node : *keys) {
            const auto key = node.value<std::string>();
            if (!key || !merged.contains(*key)) {
                fail(ctx, "unset field '" + key.value_or("<non-string>") + "' is absent from the template or repeated");
            }
            merged.erase(*key);
        }
    }
    overlay_body(merged, body);
    // The template's properties again, as the scene left them.
    toml::table properties;
    for (const auto& [key, value] : base) {
        (void)value;
        if (const toml::node* now = merged.get(key.str())) {
            properties.insert(key, *now);
        }
    }
    validate_body_template(properties, ctx, "a scene override of template properties");
    merged.erase("template");
    merged.erase("unset");
    return merged;
}

std::shared_ptr<const EphemerisTable> Loader::load_table(const std::string& file, const std::string& ctx)
{
    if (const auto it = m_tables.find(file); it != m_tables.end()) {
        return it->second;
    }
    auto table = std::make_shared<EphemerisTable>();
    std::string error;
    if (!table->load(m_asset_root / file, &error)) {
        fail(ctx, error);
    }
    m_tables[file] = table;
    return table;
}

// Spin table (tools/philae/c67p_spin.py): TOML with
//   knots = [[JD TDB, pole RA (deg), pole Dec (deg), W (deg, not wrapped), dW/dt (deg/day)], ...]
// in ascending time.
std::shared_ptr<const SpinTable> Loader::load_spin_table(const std::string& file, const std::string& ctx) const
{
    const std::string file_ctx = ctx + " spin_table '" + file + "'";
    toml::table root;
    try {
        root = toml::parse_file((m_asset_root / file).string());
    } catch (const toml::parse_error& e) {
        fail(file_ctx, std::to_string(e.source().begin.line) + ": " + std::string(e.description()));
    }
    const toml::array* knots = root["knots"].as_array();
    if (!knots || knots->empty()) {
        fail(file_ctx, "missing 'knots'");
    }
    auto table = std::make_shared<SpinTable>();
    for (const auto& node : *knots) {
        const toml::array* k = node.as_array();
        double v[5];
        for (size_t i = 0; i < 5; ++i) {
            const toml::node* x = k && k->size() == 5 ? k->get(i) : nullptr;
            if (!x || !x->is_number()) {
                fail(file_ctx, "each knot must be [JD TDB, RA, Dec, W, dW/dt]");
            }
            v[i] = x->value<double>().value_or(0.0);
        }
        SpinTable::Knot knot;
        knot.t_tdb = (v[0] - kJ2000Jd) * kSecondsPerDay;
        knot.pole_ra = v[1] * kDegToRad;
        knot.pole_dec = v[2] * kDegToRad;
        knot.w_deg = v[3];
        knot.rate_deg_per_day = v[4];
        if (!table->knots.empty() && knot.t_tdb <= table->knots.back().t_tdb) {
            fail(file_ctx, "knots must be in ascending time");
        }
        table->knots.push_back(knot);
    }
    return table;
}

// tools/dart/boulders.py, little endian: magic, two uint32 counts, two
// doubles (start TDB and spacing in seconds), then float32 diameter in m
// and the float32 position and velocity knots (km, km/s) for each track.
void Loader::load_boulders(const std::string& file, BoulderSwarm& swarm) const
{
    std::ifstream in(m_asset_root / file, std::ios::binary);
    char magic[8];
    uint32_t count, samples;
    double start, step;
    if (!in.read(magic, 8) || std::memcmp(magic, "AXBOLD1", 8) != 0 ||
        !in.read(reinterpret_cast<char*>(&count), sizeof(count)) ||
        !in.read(reinterpret_cast<char*>(&samples), sizeof(samples)) ||
        !in.read(reinterpret_cast<char*>(&start), sizeof(start)) ||
        !in.read(reinterpret_cast<char*>(&step), sizeof(step)) ||
        count == 0 || samples < 2 || uint64_t(count) * samples > 1000000 ||
        !std::isfinite(start) || !(step > 0.0) || !std::isfinite(start + samples * step)) {
        fail("boulders", "invalid track header in '" + file + "'");
    }
    swarm.tracks.resize(count);
    for (auto& track : swarm.tracks) {
        if (!in.read(reinterpret_cast<char*>(&track.diameter_m), sizeof(float)) ||
            !std::isfinite(track.diameter_m) || track.diameter_m <= 0.0f) {
            fail("boulders", "invalid diameter in '" + file + "'");
        }
        std::vector<EphemerisTable::Knot> knots;
        knots.reserve(samples);
        for (uint32_t i = 0; i < samples; ++i) {
            float s[6];
            const double t = start + i * step;
            if (!in.read(reinterpret_cast<char*>(s), sizeof(s)) ||
                !std::all_of(s, s + 6, [](float x) { return std::isfinite(x); }) ||
                (i && t <= knots.back().t)) {
                fail("boulders", "invalid state in '" + file + "'");
            }
            knots.push_back({t, {s[0], s[1], s[2]}, {s[3], s[4], s[5]}});
        }
        track.motion.set_knots(std::move(knots));
    }
}

// Belt file (tools/belts/make_belts.py), little endian:
//   char[8] "AXBELT1\0"; uint32 count; uint32 reserved; float64 epoch (JD TDB);
//   float32 a (au), e, i, node, arg_peri, mean anomaly (rad), H per object.
void Loader::load_belt(const std::string& file, const std::string& ctx, SceneBelt& belt) const
{
    std::ifstream in(m_asset_root / file, std::ios::binary);
    char magic[8];
    uint32_t counts[2];
    double epoch_jd = 0.0;
    if (!in || !in.read(magic, 8) || std::memcmp(magic, "AXBELT1", 8) != 0 ||
        !in.read(reinterpret_cast<char*>(counts), sizeof(counts)) ||
        !in.read(reinterpret_cast<char*>(&epoch_jd), sizeof(epoch_jd)) || counts[0] == 0) {
        fail(ctx, "cannot read belt '" + file + "'");
    }
    belt.epoch_tdb = (epoch_jd - kJ2000Jd) * kSecondsPerDay;
    belt.elements.resize(static_cast<size_t>(counts[0]) * SceneBelt::kStride);
    if (!in.read(reinterpret_cast<char*>(belt.elements.data()),
                 static_cast<std::streamsize>(belt.elements.size() * sizeof(float)))) {
        fail(ctx, "truncated belt '" + file + "'");
    }
}

// Ring profile file (tools/rings/make_saturn_rings.py), little endian:
//   char[8] "AXRING1\0"; float64 inner, outer radius (km); uint32 count; uint32 reserved;
//   float32 normal optical depth[count], evenly from inner to outer.
void Loader::load_ring_profile(const std::string& file, const std::string& ctx, RingSystem& rings) const
{
    std::ifstream in(m_asset_root / file, std::ios::binary);
    char magic[8];
    double radii[2];
    uint32_t counts[2];
    if (!in || !in.read(magic, 8) || std::memcmp(magic, "AXRING1", 8) != 0 ||
        !in.read(reinterpret_cast<char*>(radii), sizeof(radii)) ||
        !in.read(reinterpret_cast<char*>(counts), sizeof(counts)) || counts[0] < 2 || !(radii[1] > radii[0])) {
        fail(ctx, "cannot read ring profile '" + file + "'");
    }
    std::vector<float> tau(counts[0]);
    if (!in.read(reinterpret_cast<char*>(tau.data()), static_cast<std::streamsize>(tau.size() * sizeof(float)))) {
        fail(ctx, "truncated ring profile '" + file + "'");
    }
    rings.inner_km = radii[0];
    rings.outer_km = radii[1];
    rings.profile.clear();
    for (float t : tau) {
        rings.profile.emplace_back(std::max(t, 0.0f), 0.0f); // a thin sheet
    }
}

std::unique_ptr<MotionSource> Loader::parse_motion(const toml::table& t, const std::string& ctx, const Body* parent)
{
    const std::string type = get_string(t, "type", ctx);
    const double parent_gm = parent ? parent->gm_km3_s2 : 0.0;

    if (type == "mean_elements") {
        MeanElements el;
        el.epoch_tdb = (get_double_or(t, "epoch_jd_tdb", kJ2000Jd) - kJ2000Jd) * kSecondsPerDay;
        el.a_km = get_double(t, "a_km", ctx);
        el.e = get_double(t, "e", ctx);
        el.arg_peri_deg = get_double(t, "arg_peri_deg", ctx);
        el.mean_anomaly_deg = get_double(t, "mean_anomaly_deg", ctx);
        el.i_deg = get_double(t, "i_deg", ctx);
        el.node_deg = get_double(t, "node_deg", ctx);
        el.period_days = get_double(t, "period_days", ctx);
        el.apsis_period_years = get_double_or(t, "apsis_period_years", 0.0);
        el.node_period_years = get_double_or(t, "node_period_years", 0.0);
        el.mean_anomaly_accel_deg_per_day2 = get_double_or(t, "mean_anomaly_accel_deg_per_day2", 0.0);
        double pole[2] = {0.0, 90.0};
        if (t.contains("laplace_pole_ra_dec_deg")) {
            get_array(t, "laplace_pole_ra_dec_deg", ctx, pole, 2, 2);
        }
        el.pole_ra_deg = pole[0];
        el.pole_dec_deg = pole[1];
        if (el.e < 0.0 || el.e >= 1.0 || el.a_km <= 0.0 || el.period_days <= 0.0) {
            fail(ctx, "invalid orbital elements (need 0 <= e < 1, a > 0, period > 0)");
        }
        return std::make_unique<MeanElementOrbit>(el);
    }

    if (type == "jpl_approx_planet") {
        ApproxPlanetElements el;
        double pair[2];
        get_array(t, "a_au", ctx, pair, 2, 2);
        el.a_au = pair[0];
        el.a_rate = pair[1];
        get_array(t, "e", ctx, pair, 2, 2);
        el.e = pair[0];
        el.e_rate = pair[1];
        get_array(t, "i_deg", ctx, pair, 2, 2);
        el.i_deg = pair[0];
        el.i_rate = pair[1];
        get_array(t, "mean_longitude_deg", ctx, pair, 2, 2);
        el.mean_longitude_deg = pair[0];
        el.mean_longitude_rate = pair[1];
        get_array(t, "lon_peri_deg", ctx, pair, 2, 2);
        el.lon_peri_deg = pair[0];
        el.lon_peri_rate = pair[1];
        get_array(t, "node_deg", ctx, pair, 2, 2);
        el.node_deg = pair[0];
        el.node_rate = pair[1];
        el.b = get_double_or(t, "b", 0.0);
        el.c = get_double_or(t, "c", 0.0);
        el.s = get_double_or(t, "s", 0.0);
        el.f = get_double_or(t, "f", 0.0);
        return std::make_unique<JplApproxPlanetOrbit>(el);
    }

    if (type == "ephemeris") {
        auto table = load_table(get_string(t, "file", ctx), ctx);
        std::unique_ptr<MotionSource> fallback;
        if (const toml::table* fb = t["fallback"].as_table()) {
            fallback = parse_motion(*fb, ctx + " fallback", parent);
        }
        const std::string extrapolate = get_string_or(t, "extrapolate", "none");
        Extrapolation mode = Extrapolation::None;
        if (extrapolate == "linear") {
            mode = Extrapolation::Linear;
        } else if (extrapolate == "kepler") {
            mode = Extrapolation::Kepler;
            if (!(table->reference_gm() > 0.0) || fallback) {
                fail(ctx, "extrapolate = \"kepler\" needs a table with a reference GM (AXEPH2) and no fallback");
            }
        } else if (extrapolate != "none") {
            fail(ctx, "extrapolate must be \"none\", \"linear\" or \"kepler\"");
        }
        const double blend_days = get_double_or(t, "fallback_blend_days", 0.0);
        if (blend_days < 0.0 || (blend_days > 0.0 && !fallback)) {
            fail(ctx, "fallback_blend_days needs a fallback and must not be negative");
        }
        std::unique_ptr<MotionSource> motion = std::make_unique<EphemerisMotion>(
            std::move(table), std::move(fallback), mode, parent_gm, blend_days * kSecondsPerDay);
        if (t.contains("relative_to")) {
            // Data relative to a body defined earlier under the same parent, possibly further
            // down (e.g. Mercury for an orbiter, or the Earth under the Earth-Moon barycenter).
            const std::string anchor_name = get_string(t, "relative_to", ctx);
            std::vector<const MotionSource*> chain;
            int b = m_scene->find(anchor_name);
            while (b >= 0 && &m_scene->bodies[static_cast<size_t>(b)] != parent) {
                const Body& body = m_scene->bodies[static_cast<size_t>(b)];
                if (!body.motion) {
                    b = -1;
                    break;
                }
                chain.push_back(body.motion.get());
                b = body.parent;
            }
            if (b < 0 || chain.empty()) {
                fail(ctx, "relative_to needs a body defined earlier below the same parent, with orbits up to it");
            }
            motion = std::make_unique<OffsetMotion>(std::move(motion), std::move(chain));
        }
        return motion;
    }

    if (type == "element_table") {
        auto table = std::make_shared<ElementTable>();
        std::string error;
        if (!table->load(m_asset_root / get_string(t, "file", ctx), &error)) {
            fail(ctx, error);
        }
        return std::make_unique<ElementTableOrbit>(std::move(table));
    }

    if (type == "fixed") {
        double v[3];
        get_array(t, "ra_dec_distance_pc", ctx, v, 3, 3);
        return std::make_unique<FixedMotion>(unit_from_ra_dec(v[0] * kDegToRad, v[1] * kDegToRad) * (v[2] * kParsecKm));
    }

    if (type == "kerr_geodesic") {
        if (!parent || parent->kind != BodyKind::BlackHole || parent->gm_km3_s2 <= 0.0) {
            fail(ctx, "kerr_geodesic needs a black-hole parent with gm_km3_s2");
        }
        const toml::table* el = t["elements"].as_table();
        if (!el) {
            fail(ctx, "kerr_geodesic needs [elements]");
        }
        KerrOrbitSetup setup;
        setup.gm_km3_s2 = parent->gm_km3_s2;
        setup.spin = get_double_or(t, "spin_override", parent->spin);
        // spin_axis: "orbit_normal" (default) integrates in the orbit's own plane as if the
        // hole spun about its normal; "hole" uses the hole's pole, the plane free to turn.
        const std::string axis = get_string_or(t, "spin_axis", "orbit_normal");
        if (axis != "orbit_normal" && axis != "hole") {
            fail(ctx, "spin_axis must be \"orbit_normal\" or \"hole\"");
        }
        setup.tilted = axis == "hole";
        setup.pole = parent->pole;
        setup.elements = parse_visual_orbit(*el, ctx + " elements");
        setup.step_eta = get_double_or(t, "step_eta", setup.step_eta);
        const double a = setup.elements.a_km;
        const double period = kTwoPi * std::sqrt(a * a * a / setup.gm_km3_s2);
        const std::string epoch = get_string_or(t, "elements_epoch", "pericentre");
        if (epoch == "pericentre") {
            setup.elements_epoch_tdb = setup.elements.t_peri_tdb;
        } else if (epoch == "previous_apocentre") {
            setup.elements_epoch_tdb = setup.elements.t_peri_tdb - 0.5 * period;
        } else {
            fail(ctx, "elements_epoch must be \"pericentre\" or \"previous_apocentre\"");
        }
        if (t.contains("span_years")) {
            double years[2];
            get_array(t, "span_years", ctx, years, 2, 2);
            return std::make_unique<KerrOrbitMotion>(setup, tdb_from_julian_year(years[0]),
                                                     tdb_from_julian_year(years[1]));
        }
        return KerrOrbitMotion::rolling(setup, get_double(t, "rolling_window_days", ctx));
    }

    // A circular orbit in the parent black hole's equatorial plane (KerrCircularMotion):
    // radius_m in units of M, or "isco".
    if (type == "kerr_circular") {
        if (!parent || parent->kind != BodyKind::BlackHole || parent->gm_km3_s2 <= 0.0) {
            fail(ctx, "kerr_circular needs a black-hole parent with gm_km3_s2");
        }
        const double isco = isco_radius(parent->spin);
        const double r = get_string_or(t, "radius_m", "") == "isco" ? isco : get_double(t, "radius_m", ctx);
        if (r < isco - 1e-9) {
            fail(ctx, "radius_m is inside the ISCO: no stable circular orbit");
        }
        return std::make_unique<KerrCircularMotion>(parent->gm_km3_s2, parent->spin, r, parent->pole,
                                                    get_double_or(t, "phase_deg", 0.0));
    }

    // A geodesic of any inclination from an apoapsis, with the periapsis it
    // reaches (KerrApoapsisMotion), integrated over span_years.
    if (type == "kerr_apoapsis") {
        if (!parent || parent->kind != BodyKind::BlackHole || parent->gm_km3_s2 <= 0.0) {
            fail(ctx, "kerr_apoapsis needs a black-hole parent with gm_km3_s2");
        }
        KerrApoapsisSetup setup;
        setup.gm_km3_s2 = parent->gm_km3_s2;
        setup.spin = parent->spin;
        setup.pole = parent->pole;
        setup.apoapsis_m = get_double(t, "apoapsis_m", ctx);
        setup.periapsis_m = get_double(t, "periapsis_m", ctx);
        setup.inclination_deg = get_double_or(t, "inclination_deg", 0.0);
        setup.node_deg = get_double_or(t, "node_deg", 0.0);
        setup.arg_apoapsis_deg = get_double_or(t, "arg_apoapsis_deg", 0.0);
        setup.apoapsis_tdb = parse_time(t, "apoapsis_time", ctx);
        setup.step_eta = get_double_or(t, "step_eta", setup.step_eta);
        if (setup.periapsis_m <= horizon_radius(parent->spin) || setup.apoapsis_m <= setup.periapsis_m) {
            fail(ctx, "need horizon < periapsis_m < apoapsis_m");
        }
        double years[2];
        get_array(t, "span_years", ctx, years, 2, 2);
        return std::make_unique<KerrApoapsisMotion>(setup, tdb_from_julian_year(years[0]),
                                                    tdb_from_julian_year(years[1]));
    }

    // Fixed two-body orbits on the sky (the companion relative to the primary,
    // for the total gm_km3_s2); `scale` splits them around a barycenter.
    if (type == "visual_orbit" || type == "transit_orbit") {
        const double gm = get_double(t, "gm_km3_s2", ctx);
        if (gm <= 0.0) {
            fail(ctx, "gm_km3_s2 must be positive");
        }
        const VisualOrbit orbit = type == "visual_orbit"
                                      ? parse_visual_orbit(t, ctx, gm)
                                      : visual_orbit_from_transit(parse_transit_orbit(t, ctx), gm);
        return std::make_unique<VisualOrbitMotion>(orbit, gm);
    }

    // A binary pulsar's timing orbit (the companion relative to the pulsar, for
    // the total gm_km3_s2): visual-orbit elements at T0 (period_days is Pb there,
    // t_peri_jd_tdb is T0), plus the advance of periastron and the period
    // derivative. With `newtonian_from` (UTC), the Keplerian orbit Newtonian
    // gravity predicts from that moment on instead (a ghost to compare with).
    if (type == "post_keplerian") {
        const double gm = get_double(t, "gm_km3_s2", ctx);
        if (gm <= 0.0 || !t.contains("period_days")) {
            fail(ctx, "post_keplerian needs a positive gm_km3_s2 and period_days");
        }
        const PostKeplerianOrbit orbit = make_post_keplerian(
            parse_visual_orbit(t, ctx, gm), get_double(t, "period_days", ctx) * kSecondsPerDay,
            get_double(t, "omega_dot_deg_per_year", ctx) * kDegToRad / (kDaysPerJulianYear * kSecondsPerDay),
            get_double(t, "pb_dot", ctx), gm);
        if (t.contains("newtonian_from")) {
            return std::make_unique<VisualOrbitMotion>(
                newtonian_continuation(orbit, gm, parse_time(t, "newtonian_from", ctx)), gm);
        }
        return std::make_unique<PostKeplerianMotion>(orbit, gm);
    }

    if (type == "nbody") {
        m_nbody_bodies.push_back(m_current_body);
        return nullptr; // filled in by parse_nbody
    }

    fail(ctx, "unknown motion type '" + type + "'");
}

// "Up" on screen (ICRF): "north" (the celestial pole), "ecliptic" (its pole),
// "orbit_normal:<body>" (that body's orbital angular momentum at t_tdb) or a
// body's name (its spin pole).
glm::dvec3 Loader::parse_up(const Scene& scene, const std::string& up, const std::string& ctx, double t_tdb) const
{
    const std::string kOrbitNormal = "orbit_normal:";
    if (up.rfind('-', 0) == 0) {
        return -parse_up(scene, up.substr(1), ctx, t_tdb); // the other way up
    }
    if (up == "north") {
        return {0.0, 0.0, 1.0};
    }
    if (up == "ecliptic") {
        return ecliptic_pole_icrf();
    }
    if (up.rfind(kOrbitNormal, 0) == 0) {
        const int b = scene.find(up.substr(kOrbitNormal.size()));
        if (b < 0 || !scene.bodies[static_cast<size_t>(b)].motion) {
            fail(ctx, "orbit_normal: needs a body with an orbit");
        }
        const State s = scene.bodies[static_cast<size_t>(b)].motion->eval(t_tdb);
        return glm::normalize(glm::cross(s.position, s.velocity));
    }
    const int b = scene.find(up);
    if (b < 0) {
        fail(ctx, "up must be \"north\", \"ecliptic\", \"orbit_normal:<body>\" or a body name, or \"-\" and one of "
                  "those");
    }
    return scene.bodies[static_cast<size_t>(b)].pole;
}

int Loader::body_ref(const Scene& scene, const toml::table& t, std::string_view key, const std::string& ctx,
                     bool allow_sun) const
{
    const std::string name = get_string(t, key, ctx);
    if (allow_sun && name == "sun") {
        const int star = scene.star_index();
        return star; // -1 when the sun is not a body: handled as "the sun"
    }
    const int index = scene.find(name);
    if (index < 0) {
        fail(ctx, "unknown body '" + name + "' in '" + std::string(key) + "'");
    }
    return index;
}

void Loader::parse(const toml::table& root, Scene& out)
{
    out = Scene{};
    m_scene = &out;
    out.name = get_string(root, "name", "scene");
    const std::string calendar = get_string_or(root, "calendar", "gregorian");
    if (calendar == "kerbin") {
        out.calendar = Calendar::Kerbin;
    } else if (calendar != "gregorian") {
        fail("scene", "calendar must be \"gregorian\" or \"kerbin\"");
    }

    if (const toml::table* helio = root["origin_heliocentric"].as_table()) {
        out.origin_heliocentric = parse_motion(*helio, "origin_heliocentric", nullptr);
    }

    if (const toml::table* corona = root["corona"].as_table()) {
        out.corona.enabled = true;
        out.corona.display_gamma = get_double_or(*corona, "display_gamma", out.corona.display_gamma);
        if (!std::isfinite(out.corona.display_gamma) || out.corona.display_gamma < 0.2 ||
            out.corona.display_gamma > 1.0) {
            fail("corona", "display_gamma must be finite and in [0.2, 1]");
        }
        out.corona.display_gain = get_double_or(*corona, "display_gain", out.corona.display_gain);
        if (!std::isfinite(out.corona.display_gain) || out.corona.display_gain <= 0.0 ||
            out.corona.display_gain > 1e10) {
            fail("corona", "display_gain must be finite and in (0, 1e10]");
        }
    }

    const toml::array* bodies = root["bodies"].as_array();
    if (!bodies || bodies->empty()) {
        fail("scene", "needs at least one [[bodies]] entry");
    }

    std::unordered_map<std::string, int> index_of;
    for (size_t i = 0; i < bodies->size(); ++i) {
        const toml::table* t = (*bodies)[i].as_table();
        if (!t) {
            fail("bodies", "entries must be tables");
        }
        Body body;
        body.name = get_string(*t, "name", "bodies[" + std::to_string(i) + "]");
        std::string ctx = "body '" + body.name + "'";
        const std::optional<toml::table> resolved = resolve_body(*t, ctx);
        if (resolved) {
            t = &*resolved;
        }
        if (index_of.count(body.name)) {
            fail(ctx, "duplicate name");
        }

        if (const auto parent = (*t)["parent"].value<std::string>()) {
            const auto it = index_of.find(*parent);
            if (it == index_of.end()) {
                fail(ctx, "parent '" + *parent + "' must be defined earlier");
            }
            body.parent = it->second;
        } else if (i != 0) {
            fail(ctx, "only the first body may have no parent");
        }

        const std::string kind = get_string_or(*t, "kind", "planet");
        if (kind == "planet") {
            body.kind = BodyKind::Planet;
        } else if (kind == "star") {
            body.kind = BodyKind::Star;
        } else if (kind == "spacecraft") {
            body.kind = BodyKind::Spacecraft;
        } else if (kind == "black_hole") {
            body.kind = BodyKind::BlackHole;
        } else if (kind == "barycenter") {
            body.kind = BodyKind::Barycenter;
        } else if (kind == "ghost") {
            body.kind = BodyKind::Ghost;
        } else {
            fail(ctx, "kind must be planet, star, spacecraft, black_hole, barycenter or ghost");
        }

        body.gm_km3_s2 = get_double_or(*t, "gm_km3_s2", 0.0);
        body.body_gm_km3_s2 = get_double_or(*t, "body_gm_km3_s2", body.gm_km3_s2);
        if (const toml::node* zonal = t->get("zonal_harmonics")) {
            // [[n, J_n], ...] at gravity_radius_km
            const toml::array* terms = zonal->as_array();
            if (!terms || terms->empty()) {
                fail(ctx, "zonal_harmonics must be an array of [n, J_n]");
            }
            for (const toml::node& node : *terms) {
                const toml::array* term = node.as_array();
                const auto n = term && term->size() == 2 ? (*term)[0].value<int64_t>() : std::nullopt;
                const auto j = term && term->size() == 2 ? (*term)[1].value<double>() : std::nullopt;
                if (!n || !j || *n < 2 || *n > 20) {
                    fail(ctx, "zonal_harmonics must be an array of [n, J_n] with 2 <= n <= 20");
                }
                body.zonal_harmonics.resize(std::max(body.zonal_harmonics.size(), static_cast<size_t>(*n) + 1), 0.0);
                body.zonal_harmonics[static_cast<size_t>(*n)] = *j;
            }
            body.gravity_radius_km = get_double(*t, "gravity_radius_km", ctx);
        }
        body.spin = get_double_or(*t, "spin", 0.0);
        body.temperature_k = get_double_or(*t, "temperature_k", body.temperature_k);
        body.neutron_star = (*t)["neutron_star"].value<bool>().value_or(false);
        body.disk_inner_m = get_double_or(*t, "disk_inner_m", 0.0);
        body.disk_outer_m = get_double_or(*t, "disk_outer_m", 0.0);
        const std::string disk_profile = get_string_or(*t, "disk_profile", "thin");
        if (disk_profile != "thin" && disk_profile != "uniform") {
            fail(ctx, "disk_profile must be \"thin\" or \"uniform\"");
        }
        body.disk_uniform = disk_profile == "uniform";
        body.disk_temperature_k = get_double_or(*t, "disk_temperature_k", body.disk_temperature_k);
        body.disk_brightness = get_double_or(*t, "disk_brightness", body.disk_brightness);
        body.luminosity_solar = get_double_or(*t, "luminosity_solar", body.luminosity_solar);
        if (body.spin < 0.0 || body.spin >= 1.0) {
            fail(ctx, "spin must be in [0, 1)");
        }

        if (body.kind == BodyKind::BlackHole) {
            // Event horizon r+ = M + sqrt(M^2 - a^2) in Boyer-Lindquist coordinates.
            if (body.gm_km3_s2 <= 0.0) {
                fail(ctx, "black holes need gm_km3_s2");
            }
            if (body.disk_inner_m != 0.0 && body.disk_inner_m < isco_radius(body.spin)) {
                fail(ctx, "disk_inner_m is inside the ISCO");
            }
            if (const toml::table* flow = (*t)["hot_flow"].as_table()) {
                const std::string fctx = ctx + " hot_flow";
                if (body.disk_outer_m > 0.0) {
                    fail(fctx, "hot_flow replaces the thin disk: leave out disk_outer_m");
                }
                if (get_string_or(*flow, "model", "") != "riaf") {
                    fail(fctx, "model must be \"riaf\"");
                }
                RiafParams p;
                p.n_e0_cm3 = get_double(*flow, "n_e0_cm3", fctx);
                p.t_e0_k = get_double(*flow, "t_e0_k", fctx);
                p.beta = get_double_or(*flow, "beta", p.beta);
                p.outer_m = get_double_or(*flow, "outer_m", p.outer_m);
                if (p.n_e0_cm3 <= 0.0) {
                    fail(fctx, "n_e0_cm3 must be positive");
                }
                if (p.t_e0_k <= 0.0) {
                    fail(fctx, "t_e0_k must be positive");
                }
                if (p.beta <= 0.0) {
                    fail(fctx, "beta must be positive");
                }
                if (p.outer_m <= isco_radius(body.spin)) {
                    fail(fctx, "outer_m must lie beyond the ISCO");
                }
                if (p.outer_m > kHotFlowMaxOuterM) {
                    fail(fctx, "outer_m must be at most 120 M: rays farther out are not integrated");
                }
                body.hot_flow = p;
                body.hot_flow_display_gain = get_double_or(*flow, "display_gain", 1.0);
                if (body.hot_flow_display_gain <= 0.0) {
                    fail(fctx, "display_gain must be positive");
                }
                // Flares (scene/flares.hpp): random ones at most one per 6-hour slot.
                FlareSettings& flares = body.hot_flow_flares;
                flares.random_per_day = get_double_or(*flow, "random_flares_per_day", 0.0);
                flares.seed = static_cast<uint64_t>(get_double_or(*flow, "flare_seed", 1.0));
                body.flare_t_s_k = get_double_or(*flow, "flare_t_s_k", 0.0);
                body.flare_tau0 = get_double_or(*flow, "flare_tau0", body.flare_tau0);
                body.flare_diameter_m = get_double_or(*flow, "flare_diameter_m", body.flare_diameter_m);
                if (flares.random_per_day < 0.0 || flares.random_per_day > 4.0) {
                    fail(fctx, "random_flares_per_day must be in [0, 4] (one per 6-hour slot at most)");
                }
                if (body.flare_tau0 <= 0.0) {
                    fail(fctx, "flare_tau0 must be positive");
                }
                if (body.flare_diameter_m <= 0.0) {
                    fail(fctx, "flare_diameter_m must be positive");
                }
                body.flare_display_gain = get_double_or(*flow, "flare_display_gain", 1.0);
                if (body.flare_display_gain <= 0.0) {
                    fail(fctx, "flare_display_gain must be positive");
                }
                if (const toml::array* list = (*flow)["flares"].as_array()) {
                    for (const toml::node& node : *list) {
                        const toml::table* ft = node.as_table();
                        if (!ft) {
                            fail(fctx, "flares must be tables");
                        }
                        const std::string rctx = fctx + " flares";
                        FlareRecord r;
                        r.t_peak_tdb = parse_time(*ft, "time", rctx);
                        r.duration_s = get_double(*ft, "duration_min", rctx) * 60.0;
                        r.radius_m = get_double(*ft, "radius_m", rctx);
                        r.phase_deg = get_double_or(*ft, "phase_deg", 0.0);
                        if (r.duration_s <= 0.0) {
                            fail(rctx, "duration_min must be positive");
                        }
                        if (r.radius_m <= isco_radius(body.spin) || r.radius_m > p.outer_m) {
                            fail(rctx, "radius_m must lie between the ISCO and outer_m");
                        }
                        flares.recorded.push_back(r);
                    }
                }
            }
            const double m = body.gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
            body.equatorial_radius_km = body.polar_radius_km = m + m * std::sqrt(1.0 - body.spin * body.spin);
            body.equatorial_radius_b_km = body.equatorial_radius_km;
        } else if (t->contains("hot_flow")) {
            fail(ctx, "only black holes have a hot_flow");
        } else if (body.kind == BodyKind::Barycenter || body.kind == BodyKind::Ghost) {
            body.equatorial_radius_km = body.equatorial_radius_b_km = body.polar_radius_km = 1.0;
        } else if (t->contains("roche")) {
            // Sized by its Roche lobe once every body is loaded.
            if (t->contains("radii_km")) {
                fail(ctx, "a star filling its Roche lobe takes its size from the lobe: leave out radii_km");
            }
        } else {
            // [mean], [equatorial, polar] or [a, b, c] (a along the prime meridian).
            double radii[3] = {0.0, 0.0, 0.0};
            get_array(*t, "radii_km", ctx, radii, 1, 3);
            const bool triaxial = radii[2] > 0.0;
            body.equatorial_radius_km = radii[0];
            body.equatorial_radius_b_km = triaxial ? radii[1] : radii[0];
            body.polar_radius_km = triaxial ? radii[2] : (radii[1] > 0.0 ? radii[1] : radii[0]);
            if (body.equatorial_radius_b_km <= 0.0 || body.polar_radius_km <= 0.0 ||
                body.equatorial_radius_km < body.equatorial_radius_b_km) {
                fail(ctx, "radii must be positive (and a >= b for [a, b, c])");
            }
        }

        double pole[2] = {0.0, 90.0};
        if (t->contains("pole_ra_dec_deg")) {
            get_array(*t, "pole_ra_dec_deg", ctx, pole, 2, 2);
        }
        body.pole_ra = pole[0] * kDegToRad;
        body.pole_dec = pole[1] * kDegToRad;
        body.pole = unit_from_ra_dec(body.pole_ra, body.pole_dec);
        if (const toml::table* sky = (*t)["spin_sky"].as_table()) {
            // The spin as a visual orbit's angular momentum: its node and inclination on the sky
            // at the star's place (i below 90 deg: turning counterclockwise as seen, the pole
            // toward us), the convention of visual orbits and disks.
            const std::string sctx = ctx + " spin_sky";
            if (t->contains("pole_ra_dec_deg")) {
                fail(sctx, "replaces pole_ra_dec_deg");
            }
            double place[2];
            get_array(*sky, "ra_dec_deg", sctx, place, 2, 2);
            VisualOrbit plane;
            plane.i_deg = get_double(*sky, "i_deg", sctx);
            plane.node_deg = get_double(*sky, "node_deg", sctx);
            plane.ra_deg = place[0];
            plane.dec_deg = place[1];
            body.pole = glm::normalize(visual_orbit_frame(plane)[2]);
            body.pole_ra = std::atan2(body.pole.y, body.pole.x);
            body.pole_dec = std::asin(std::clamp(body.pole.z, -1.0, 1.0));
        }
        if (const toml::table* jet = (*t)["jet"].as_table()) {
            if (body.kind != BodyKind::BlackHole) {
                fail(ctx, "only black holes have a jet");
            }
            body.jet = parse_jet(*jet, ctx + " jet", body);
        }

        double pm[3] = {0.0, 0.0, 0.0}; // W0 deg, deg/day, optional deg/day^2
        if (t->contains("prime_meridian_deg")) {
            get_array(*t, "prime_meridian_deg", ctx, pm, 2, 3);
        }
        body.pm_w0_deg = pm[0];
        body.pm_rate_deg_per_day = pm[1];
        body.pm_accel_deg_per_day2 = pm[2];
        // pole_ra_dec_deg is then the angular momentum direction.
        if (const toml::table* fp = (*t)["free_precession"].as_table()) {
            const std::string fp_ctx = ctx + ".free_precession";
            if (t->contains("prime_meridian_deg")) {
                fail(fp_ctx, "free precession replaces prime_meridian_deg");
            }
            Body::FreePrecession& motion = body.free_precession;
            motion.enabled = true;
            motion.nutation_deg = get_double(*fp, "nutation_deg", fp_ctx);
            motion.precession_deg_per_day = 360.0 / get_double(*fp, "precession_period_days", fp_ctx);
            motion.spin_deg_per_day = 360.0 / get_double(*fp, "spin_period_days", fp_ctx);
            motion.epoch_tdb = parse_time(*fp, "epoch", fp_ctx);
            double phases[2] = {0.0, 0.0};
            if (fp->contains("phases_deg")) {
                get_array(*fp, "phases_deg", fp_ctx, phases, 2, 2);
            }
            motion.phi0_deg = phases[0];
            motion.psi0_deg = phases[1];
        }
        if (t->contains("spin_table")) {
            if (t->contains("pole_ra_dec_deg") || t->contains("prime_meridian_deg") || body.free_precession.enabled) {
                fail(ctx, "spin_table replaces pole_ra_dec_deg, prime_meridian_deg and free_precession");
            }
            body.spin_table = load_spin_table(get_string(*t, "spin_table", ctx), ctx);
            const SpinTable::Knot& first = body.spin_table->knots.front();
            body.pole_ra = first.pole_ra;
            body.pole_dec = first.pole_dec;
            body.pole = unit_from_ra_dec(body.pole_ra, body.pole_dec);
            body.pm_w0_deg = std::fmod(first.w_deg - first.rate_deg_per_day * first.t_tdb / kSecondsPerDay, 360.0);
            body.pm_rate_deg_per_day = first.rate_deg_per_day;
        }
        if ((*t)["synchronous"].value<bool>().value_or(false)) {
            // Turns with its orbit, its long axis (x) toward the parent: for moons whose IAU
            // rotation model has drifted off their orbit (Janus and Epimetheus).
            if (body.parent < 0 || t->contains("pole_ra_dec_deg") || t->contains("prime_meridian_deg") ||
                body.free_precession.enabled || body.spin_table) {
                fail(ctx, "synchronous replaces pole_ra_dec_deg, prime_meridian_deg, free_precession and spin_table, "
                          "and needs a parent");
            }
            body.synchronous_with = body.parent;
        }
        if (t->contains("point_at")) {
            // After the bodies it may name: the Sun also means the direction in a scene without one.
            if (t->contains("pole_ra_dec_deg") || t->contains("prime_meridian_deg") || body.free_precession.enabled ||
                body.spin_table || body.synchronous_with >= 0) {
                fail(ctx, "point_at replaces pole_ra_dec_deg, prime_meridian_deg, free_precession, spin_table and "
                          "synchronous");
            }
            const std::string target = get_string(*t, "point_at", ctx);
            const auto it = index_of.find(target);
            body.point_at = it != index_of.end() ? it->second : -1;
            body.point_at_sun = body.point_at < 0 && target == "Sun";
            if (body.point_at < 0 && !body.point_at_sun) {
                fail(ctx, "point_at must name a body defined earlier: " + target);
            }
        }
        body.fill_light = get_double_or(*t, "fill_light", 0.0);
        if (t->contains("pole_rate_deg_per_century")) {
            double rate[2];
            get_array(*t, "pole_rate_deg_per_century", ctx, rate, 2, 2);
            body.pole_rate_deg_per_century = glm::dvec2(rate[0], rate[1]);
        }
        if (const toml::array* angles = (*t)["nut_prec_angles"].as_array()) {
            for (const auto& node : *angles) {
                const toml::array* terms = node.as_array();
                if (!terms || terms->size() < 2 || terms->size() > 3 ||
                    !std::all_of(terms->begin(), terms->end(), [](const toml::node& n) { return n.is_number(); })) {
                    fail(ctx, "nut_prec_angles must be [deg, deg per century(, deg per century^2)] arrays");
                }
                body.nut_prec_angles.emplace_back((*terms)[0].value<double>().value_or(0.0),
                                                  (*terms)[1].value<double>().value_or(0.0),
                                                  terms->size() > 2 ? (*terms)[2].value<double>().value_or(0.0) : 0.0);
            }
        }
        for (const auto& [key, terms] : {std::pair<const char*, std::vector<double>*>{"nut_prec_ra", &body.nut_prec_ra},
                                         {"nut_prec_dec", &body.nut_prec_dec},
                                         {"nut_prec_pm", &body.nut_prec_pm}}) {
            if (const toml::array* values = (*t)[key].as_array()) {
                for (const auto& node : *values) {
                    if (!node.is_number()) {
                        fail(ctx, std::string(key) + " must be numbers (degrees)");
                    }
                    terms->push_back(node.value<double>().value_or(0.0));
                }
            }
        }

        body.color = parse_color(*t, "color", ctx, glm::vec3(0.8f));
        body.orbit_color = parse_color(*t, "orbit_color", ctx, glm::vec3(0.6f));

        if (const toml::table* p = (*t)["pulsar"].as_table()) {
            if (body.kind != BodyKind::Star) {
                fail(ctx, "only stars can be pulsars");
            }
            body.pulsar.enabled = true;
            body.pulsar.display_period_s = get_double_or(*p, "display_period_s", body.pulsar.display_period_s);
            body.pulsar.magnetic_inclination_deg =
                get_double_or(*p, "magnetic_inclination_deg", body.pulsar.magnetic_inclination_deg);
            body.pulsar.beam_half_angle_deg = get_double_or(*p, "beam_half_angle_deg", body.pulsar.beam_half_angle_deg);
            body.pulsar.beam_color = parse_color(*p, "beam_color", ctx + " pulsar", body.pulsar.beam_color);
            body.pulsar.beam_cutoff = (*p)["beam_cutoff"].value<bool>().value_or(false);
            body.pulsar.spin_period_s = get_double_or(*p, "spin_period_s", 0.0);
            if (body.pulsar.spin_period_s < 0.0) {
                fail(ctx, "pulsar spin_period_s must be positive");
            }
            if (body.pulsar.spin_period_s > 0.0) {
                body.pulsar.light_cylinder_km = light_cylinder_km(body.pulsar.spin_period_s);
                if (!(body.pulsar.light_cylinder_km > 2.0 * body.equatorial_radius_km)) {
                    fail(ctx, "pulsar light cylinder (c P / 2 pi) must lie well outside the star");
                }
                body.pulsar.field_lines = pulsar_field_lines(body.pulsar.magnetic_inclination_deg, body.equatorial_radius_km,
                                                             body.pulsar.light_cylinder_km);
            }
            if (const toml::table* precession = (*p)["geodetic_precession"].as_table()) {
                auto& prec = body.pulsar.precession;
                const std::string pctx = ctx + " pulsar geodetic_precession";
                prec.enabled = true;
                prec.misalignment_deg = get_double(*precession, "misalignment_deg", pctx);
                prec.epoch_tdb = tdb_from_julian_year(get_double(*precession, "epoch_year", pctx));
                if (!(prec.misalignment_deg >= 0.0 && prec.misalignment_deg <= 180.0) ||
                    !std::isfinite(prec.epoch_tdb)) {
                    fail(pctx, "needs 0 <= misalignment_deg <= 180 and a finite epoch_year");
                }
            }
            if (body.pulsar.display_period_s <= 0.0 || body.pulsar.beam_half_angle_deg <= 0.0) {
                fail(ctx, "pulsar display_period_s and beam_half_angle_deg must be positive");
            }
            m_pulsar_axes.emplace_back(static_cast<int>(out.bodies.size()),
                                       get_string(*p, "spin_axis_orbit_normal", ctx + " pulsar"));
        }

        // [bodies.roche]: a star filling its Roche lobe (see RocheStar).
        if (const toml::table* r = (*t)["roche"].as_table()) {
            const std::string rctx = ctx + " roche";
            if (body.kind != BodyKind::Star || (*t)["pulsation"].as_table()) {
                fail(ctx, "only a star that does not pulsate can fill its Roche lobe");
            }
            RocheSpec spec;
            spec.body = static_cast<int>(out.bodies.size());
            spec.companion = get_string(*r, "companion", rctx);
            spec.gravity_darkening = get_double(*r, "gravity_darkening", rctx);
            spec.albedo = get_double(*r, "albedo", rctx);
            if (spec.gravity_darkening < 0.0 || spec.albedo < 0.0 || spec.albedo > 1.0) {
                fail(rctx, "needs gravity_darkening >= 0 and 0 <= albedo <= 1");
            }
            m_roche_stars.push_back(spec);
        }

        // [[bodies.flares]]: recorded flares of a star (see StarFlare).
        if (const toml::array* flares = (*t)["flares"].as_array()) {
            const std::string fctx = ctx + " flares";
            if (body.kind != BodyKind::Star || t->contains("roche")) {
                fail(ctx, "only a spherical star can have flares");
            }
            for (const toml::node& flare_node : *flares) {
                const toml::table* f = flare_node.as_table();
                if (!f) {
                    fail(fctx, "must be tables");
                }
                StarFlare flare;
                flare.t_zero_tdb = parse_time(*f, "time", fctx);
                flare.temperature_k = get_double(*f, "temperature_k", fctx);
                flare.peak_disk_share = get_double(*f, "peak_disk_share", fctx);
                flare.site_offset_deg = get_double_or(*f, "site_offset_deg", flare.site_offset_deg);
                if (f->contains("site_longitude_deg")) { // fixed on the star: longitude as for starspots
                    const double lon = get_double(*f, "site_longitude_deg", fctx) * kDegToRad;
                    const double lat = get_double(*f, "site_latitude_deg", fctx) * kDegToRad;
                    flare.site_body_fixed = true;
                    flare.site_body =
                        glm::dvec3(std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon), std::sin(lat));
                }
                flare.surface_scale = get_double_or(*f, "surface_scale", 1.0);
                double window[2] = {0.0, 0.0};
                get_array(*f, "window_hours", fctx, window, 2, 2);
                flare.before_s = window[0] * 3600.0;
                flare.after_s = window[1] * 3600.0;
                const std::string file = get_string(*f, "curve", fctx);
                std::ifstream in(m_asset_root / file);
                if (!in) {
                    fail(fctx, "cannot open " + file);
                }
                std::string line;
                bool header_seen = false;
                while (std::getline(in, line)) { // "minutes,flux", '#' comments
                    if (line.empty() || line[0] == '#') {
                        continue;
                    }
                    if (!header_seen) {
                        header_seen = true;
                        continue;
                    }
                    char* end = nullptr;
                    const double minutes = std::strtod(line.c_str(), &end);
                    const double value = *end == ',' ? std::strtod(end + 1, nullptr) : 0.0;
                    if (value <= 0.0 || (!flare.t_s.empty() && minutes * 60.0 <= flare.t_s.back())) {
                        fail(fctx, "bad line in " + file + ": " + line);
                    }
                    flare.t_s.push_back(minutes * 60.0);
                    flare.factor.push_back(value);
                    flare.peak_factor = std::max(flare.peak_factor, value);
                }
                if (flare.t_s.size() < 2 || flare.temperature_k <= 0.0 || flare.peak_disk_share <= 0.0 ||
                    flare.surface_scale <= 0.0) {
                    fail(fctx, "needs a curve of 2 points or more, temperature_k, peak_disk_share and surface_scale > 0");
                }
                body.flares.push_back(std::move(flare));
            }
        }

        // [bodies.starspots]: dark spots fixed on a star (see StarSpots).
        if (const toml::table* s = (*t)["starspots"].as_table()) {
            const std::string sctx = ctx + " starspots";
            if (body.kind != BodyKind::Star || (*t)["pulsation"].as_table() || t->contains("roche")) {
                fail(ctx, "only a spherical star that does not pulsate can have starspots");
            }
            body.starspots.temperature_ratio = get_double(*s, "temperature_ratio", sctx);
            body.starspots.surface_scale = get_double_or(*s, "surface_scale", 1.0);
            const toml::array* epochs = (*s)["epochs"].as_array();
            if (!epochs || epochs->empty() || body.starspots.temperature_ratio <= 0.0 ||
                body.starspots.temperature_ratio >= 1.0 || body.starspots.surface_scale <= 0.0) {
                fail(sctx, "needs [[epochs]], 0 < temperature_ratio < 1 and surface_scale > 0");
            }
            for (const toml::node& epoch_node : *epochs) {
                const toml::table* e = epoch_node.as_table();
                const toml::array* spots = e ? (*e)["spots"].as_array() : nullptr;
                if (!spots || spots->size() > static_cast<size_t>(kMaxStarSpots)) {
                    fail(sctx, "each epoch needs spots = [...], at most 4");
                }
                StarSpotEpoch epoch;
                if (e->contains("from_year")) {
                    epoch.from_tdb = tdb_from_julian_year(get_double(*e, "from_year", sctx));
                }
                if (!body.starspots.epochs.empty() && epoch.from_tdb <= body.starspots.epochs.back().from_tdb) {
                    fail(sctx, "epochs must be in order of from_year");
                }
                for (const toml::node& spot_node : *spots) {
                    const toml::table* spot = spot_node.as_table();
                    if (!spot) {
                        fail(sctx, "spots must be tables");
                    }
                    // Longitude from the x axis, in the sense of the rotation.
                    const double lon = get_double(*spot, "longitude_deg", sctx) * kDegToRad;
                    const double lat = get_double(*spot, "latitude_deg", sctx) * kDegToRad;
                    const StarSpot added{
                        glm::dvec3(std::cos(lat) * std::cos(lon), std::cos(lat) * std::sin(lon), std::sin(lat)),
                        get_double(*spot, "radius_deg", sctx) * kDegToRad};
                    for (const StarSpot& other : epoch.spots) { // the facets would count the overlap twice
                        if (std::acos(glm::dot(added.direction, other.direction)) < added.radius_rad + other.radius_rad) {
                            fail(sctx, "the spots of one epoch must not overlap");
                        }
                    }
                    epoch.spots.push_back(added);
                }
                build_star_spot_facets(epoch);
                body.starspots.epochs.push_back(std::move(epoch));
            }
        }

        // [bodies.pulsation]: a Cepheid's cycle (see Pulsation).
        if (const toml::table* p = (*t)["pulsation"].as_table()) {
            const std::string pctx = ctx + " pulsation";
            if (body.kind != BodyKind::Star) {
                fail(ctx, "only stars can pulsate");
            }
            auto pulsation = std::make_shared<Pulsation>();
            load_pulsation_table(get_string(*p, "table", pctx), pctx, *pulsation);
            pulsation->epoch_tdb = (get_double(*p, "epoch_jd_tdb", pctx) - kJ2000Jd) * kSecondsPerDay;
            pulsation->epoch_phase = get_double(*p, "epoch_phase", pctx);
            pulsation->period_s = get_double(*p, "period_days", pctx) * kSecondsPerDay;
            pulsation->period_change = get_double_or(*p, "period_change_s_per_year", 0.0) /
                                       (kDaysPerJulianYear * kSecondsPerDay);
            if (pulsation->period_s <= 0.0) {
                fail(pctx, "period_days must be positive");
            }
            body.pulsation = std::move(pulsation);
        }

        const std::string style = get_string_or(*t, "style", "solid");
        if (style == "solid") {
            body.style = SurfaceStyle::Solid;
        } else if (style == "gas_giant") {
            body.style = SurfaceStyle::GasGiantBands;
        } else if (style == "saturn") {
            body.style = SurfaceStyle::Saturn;
        } else if (style == "death_star") {
            body.style = SurfaceStyle::DeathStar;
        } else {
            fail(ctx, "unknown style '" + style + "'");
        }

        body.trail = parse_trail_mode(
            get_string_or(*t, "trail", body.kind == BodyKind::Spacecraft ? "history" : "orbit"), ctx);
        body.label = (*t)["label"].value<bool>().value_or(true);
        body.hr_diagram = (*t)["hr_diagram"].value<bool>().value_or(true);
        body.main_sequence = (*t)["main_sequence"].value<bool>();
        body.white_dwarf = (*t)["white_dwarf"].value<bool>().value_or(false);
        if (body.white_dwarf && (body.kind != BodyKind::Star || body.main_sequence.value_or(false))) {
            fail(ctx, "white_dwarf is a star's class, other than main_sequence");
        }
        body.trail_history_days = get_double_or(*t, "trail_history_days", 0.0);
        body.trail_linger_days = get_double_or(*t, "trail_linger_days", 0.0);
        body.mark_periapsides = (*t)["mark_periapsides"].value<bool>().value_or(false);
        if (body.mark_periapsides && body.trail_history_days <= 0.0) {
            fail(ctx, "mark_periapsides needs trail_history_days (the span searched for periapsides)");
        }

        body.texture = get_string_or(*t, "texture", "");
        body.texture_left_lon_deg = get_double_or(*t, "texture_left_lon_deg", -180.0);
        const std::string direction = get_string_or(*t, "texture_lon_direction", "east");
        if (direction != "east" && direction != "west") {
            fail(ctx, "texture_lon_direction must be \"east\" or \"west\"");
        }
        body.texture_west_positive = direction == "west";

        auto load_shape = [&](const std::string& file, const std::string& shape_ctx) {
            auto model = std::make_shared<ShapeModel>();
            std::string error;
            if (!load_shape_model(m_asset_root / file, *model, &error)) {
                fail(shape_ctx, error);
            }
            return model;
        };
        if (const std::string shape = get_string_or(*t, "shape", ""); !shape.empty()) {
            body.shape = load_shape(shape, ctx);
            if (!body.texture.empty() && body.shape->map_u.empty()) {
                fail(ctx, "this shape model has no map coordinates for a texture");
            }
            if (body.texture.empty() && !body.shape->map_v.empty()) {
                fail(ctx, "this shape model's atlas needs a texture");
            }
        }
        // [bodies.rotor]: a mesh turning about the body z axis (Body::Rotor).
        if (const toml::table* r = (*t)["rotor"].as_table()) {
            const std::string rctx = ctx + " rotor";
            if (!body.shape) {
                fail(ctx, "a rotor needs the body's own shape model");
            }
            if (r->contains("shape")) {
                body.rotor.shape = load_shape(get_string(*r, "shape", rctx), rctx);
            }
            body.rotor.period_s = get_double(*r, "period_s", rctx);
            if (!std::isfinite(body.rotor.period_s) || body.rotor.period_s <= 0.0) {
                fail(rctx, "period_s must be finite and positive");
            }
        }
        // [bodies.shape_after]: another shape model from a time on (Body::ShapeAfter), in the
        // same atlas as `shape`.
        if (const toml::table* a = (*t)["shape_after"].as_table()) {
            const std::string actx = ctx + " shape_after";
            if (!body.shape) {
                fail(ctx, "shape_after needs the body's own shape model");
            }
            body.shape_after.shape = load_shape(get_string(*a, "shape", actx), actx);
            body.shape_after.t_tdb = parse_event_time(*a, actx, m_scene->calendar);
            if (body.shape_after.shape->map_v.empty() != body.shape->map_v.empty()) {
                fail(actx, "both shape models need the same kind of texture coordinates");
            }
        }

        if (const toml::table* rings = (*t)["rings"].as_table()) {
            const std::string rctx = ctx + " rings";
            body.rings.color = parse_color(*rings, "color", rctx, glm::vec3(1.0f));
            body.rings.gain = get_double_or(*rings, "gain", 1.0);
            body.rings.phase_g = get_double_or(*rings, "phase_g", 0.0);
            if (body.rings.gain < 0.0 || std::abs(body.rings.phase_g) >= 1.0) {
                fail(rctx, "gain must not be negative and |phase_g| must be < 1");
            }
            const toml::array* bands = (*rings)["bands"].as_array();
            const bool has_profile = rings->contains("profile");
            if ((!bands || bands->empty()) == !has_profile) {
                fail(rctx, "needs either a profile file or [[bodies.rings.bands]]");
            }
            if (has_profile) {
                load_ring_profile(get_string(*rings, "profile", rctx), rctx, body.rings);
                if (body.rings.inner_km < body.equatorial_radius_km) {
                    fail(rctx, "the profile starts inside the planet");
                }
            }
            for (size_t k = 0; bands && k < bands->size(); ++k) {
                const toml::node& node = (*bands)[k];
                const toml::table* b = node.as_table();
                if (!b) {
                    fail(rctx, "bands must be tables");
                }
                RingBand band;
                band.name = get_string_or(*b, "name", "");
                band.inner_km = get_double(*b, "inner_km", rctx);
                band.outer_km = get_double(*b, "outer_km", rctx);
                band.optical_depth = get_double(*b, "optical_depth", rctx);
                band.thickness_km = get_double_or(*b, "thickness_km", 0.0);
                if (!(band.inner_km >= body.equatorial_radius_km && band.outer_km > band.inner_km) ||
                    band.optical_depth < 0.0 || band.thickness_km < 0.0) {
                    fail(rctx, "band '" + band.name +
                                   "' needs radius <= inner_km < outer_km and non-negative depth and thickness");
                }
                band.inner_ae_km = get_double_or(*b, "inner_ae_km", 0.0);
                band.outer_ae_km = get_double_or(*b, "outer_ae_km", 0.0);
                band.peri_deg = get_double_or(*b, "peri_deg", 0.0);
                band.peri_rate_deg_per_day = get_double_or(*b, "peri_rate_deg_per_day", 0.0);
                band.a_sin_i_km = get_double_or(*b, "a_sin_i_km", 0.0);
                band.node_deg = get_double_or(*b, "node_deg", 0.0);
                band.node_rate_deg_per_day = get_double_or(*b, "node_rate_deg_per_day", 0.0);
                band.arc_length_deg = get_double_or(*b, "arc_length_deg", 0.0);
                band.display_gain = get_double_or(*b, "display_gain", 1.0);
                band.arc_center_deg = get_double_or(*b, "arc_center_deg", 0.0);
                band.arc_rate_deg_per_day = get_double_or(*b, "arc_rate_deg_per_day", 0.0);
                if (!(band.arc_length_deg >= 0.0 && band.arc_length_deg < 360.0)) {
                    fail(rctx, "band '" + band.name + "' needs 0 <= arc_length_deg < 360");
                }
                const auto read_fade = [&](const char* key, double* from, double* to) {
                    if (!b->contains(key)) {
                        return;
                    }
                    const std::string fctx = rctx + " band '" + band.name + "' " + key;
                    const toml::array* span = (*b)[key].as_array();
                    double ends[2] = {0.0, 0.0};
                    for (size_t e = 0; e < 2; ++e) {
                        const std::optional<std::string> text =
                            span && span->size() == 2 ? (*span)[e].value<std::string>() : std::nullopt;
                        if (!text || !parse_utc(text->c_str(), &ends[e])) {
                            fail(fctx, "must be two dates, [\"YYYY-MM-DD[ HH:MM[:SS]]\", ...] (UTC)");
                        }
                    }
                    if (!(ends[1] > ends[0])) {
                        fail(fctx, "must end after it starts");
                    }
                    *from = ends[0];
                    *to = ends[1];
                };
                read_fade("fade_out", &band.fade_from_tdb, &band.fade_to_tdb);
                read_fade("fade_in", &band.fade_in_from_tdb, &band.fade_in_to_tdb);
                // The edges must not cross: the width varies by the difference of their a e.
                if (band.inner_ae_km < 0.0 || band.outer_ae_km < 0.0 || band.a_sin_i_km < 0.0 ||
                    std::abs(band.outer_ae_km - band.inner_ae_km) >= band.outer_km - band.inner_km ||
                    band.inner_km - band.inner_ae_km < body.equatorial_radius_km) {
                    fail(rctx, "band '" + band.name +
                                   "' needs non-negative a e and a sin i, edges that do not cross, and its"
                                   " periapsis outside the planet");
                }
                body.rings.bands.push_back(band);
            }
            if (!body.rings.bands.empty()) {
                rasterize_ring_bands(body.rings, kBandProfileSamples);
            }
            if (body.rings.shaped()) {
                if (body.rings.bands.size() > static_cast<size_t>(kMaxShapedRingBands)) {
                    fail(rctx, "at most " + std::to_string(kMaxShapedRingBands) + " bands with eccentric, inclined or partial rings");
                }
                body.rings.epoch_tdb = rings->contains("epoch")
                                           ? parse_time(*rings, "epoch", rctx)
                                           : (get_double(*rings, "epoch_jd_tdb", rctx) - kJ2000Jd) * kSecondsPerDay;
            }
        }

        if (const toml::table* atmosphere = (*t)["atmosphere"].as_table()) {
            if (body.kind != BodyKind::Planet || body.shape) {
                fail(ctx, "only ellipsoidal planets and moons can have an atmosphere");
            }
            body.atmosphere = parse_atmosphere(*atmosphere, ctx + " atmosphere");
            Atmosphere& a = body.atmosphere;
            if (a.refractivity > 0.0) {
                const double radius = body.equatorial_radius_km + a.deck_altitude_km;
                const double h = a.rayleigh_scale_height_km;
                // n(r) r must increase at every altitude: ducted rays have no single turning point.
                const double min_slope = radius >= 2.0 * h
                    ? 1.0 + a.refractivity * (1.0 - radius / h)
                    : 1.0 - a.refractivity * std::exp(radius / h - 2.0);
                if (!std::isfinite(radius) || radius <= 0.0 || !std::isfinite(h) ||
                    !std::isfinite(a.height_km) || !std::isfinite(a.haze_scale_height_km) ||
                    !std::isfinite(min_slope) || min_slope <= 0.0 ||
                    a.refractivity * radius >= a.height_km ||
                    !std::isfinite(glm::length(a.rayleigh_depth)) || !std::isfinite(glm::length(a.haze_depth))) {
                    fail(ctx, "refraction requires finite optics, a positive radius, increasing n(r)*r and a shell above n(base)*base");
                }
                a.refraction = std::make_shared<RefractionProfile>(atmosphere_refraction_profile(a, radius));
            }
        }
        if (const toml::table* lights = (*t)["night_lights"].as_table()) {
            const std::string lctx = ctx + " night_lights";
            if (body.kind != BodyKind::Planet || body.shape || body.texture.empty()) {
                fail(ctx, "only ellipsoidal planets and moons with a texture can have night lights");
            }
            body.night_lights.texture = get_string(*lights, "texture", lctx);
            body.night_lights.color = parse_color(*lights, "color", lctx, glm::vec3(1.0f));
            body.night_lights.gain = get_double(*lights, "gain", lctx);
            if (!(body.night_lights.gain > 0.0)) {
                fail(lctx, "gain must be positive");
            }
        }
        if (const toml::table* relief = (*t)["relief"].as_table()) {
            const std::string rctx = ctx + " relief";
            if (body.kind != BodyKind::Planet || body.shape || body.texture.empty()) {
                fail(ctx, "only ellipsoidal planets and moons with a texture can have a relief map");
            }
            body.relief.texture = get_string(*relief, "texture", rctx);
            body.relief.exaggeration = get_double_or(*relief, "exaggeration", 1.0);
            if (!(body.relief.exaggeration > 0.0) || !std::isfinite(body.relief.exaggeration)) {
                fail(rctx, "exaggeration must be positive");
            }
        }
        if (const toml::table* clouds = (*t)["clouds"].as_table()) {
            const std::string cctx = ctx + " clouds";
            if (body.kind != BodyKind::Planet || body.shape || body.texture.empty()) {
                fail(ctx, "only ellipsoidal planets and moons with a texture can have clouds");
            }
            body.clouds.texture = get_string(*clouds, "texture", cctx);
            body.clouds.albedo = get_double(*clouds, "albedo", cctx);
            if (!(body.clouds.albedo > 0.0) || !(body.clouds.albedo <= 1.0)) {
                fail(cctx, "albedo must be above 0 and at most 1");
            }
            body.clouds.tropical_drift_deg_per_day = get_double_or(*clouds, "tropical_drift_deg_per_day", 0.0);
            body.clouds.midlatitude_drift_deg_per_day = get_double_or(*clouds, "midlatitude_drift_deg_per_day", 0.0);
            // More than this and the two copies of the picture are sheared out of recognition.
            if (!(std::abs(body.clouds.tropical_drift_deg_per_day) <= 30.0) ||
                !(std::abs(body.clouds.midlatitude_drift_deg_per_day) <= 30.0)) {
                fail(cctx, "the drifts must be within 30 degrees per day");
            }
        }
        if (const toml::table* sea = (*t)["sea"].as_table()) {
            const std::string sctx = ctx + " sea";
            if (body.relief.texture.empty()) {
                fail(ctx, "a sea needs the relief map, which says where the water is");
            }
            body.sea.wind_m_s = get_double(*sea, "wind_m_s", sctx);
            body.sea.refractive_index = get_double(*sea, "refractive_index", sctx);
            if (!(body.sea.wind_m_s >= 0.0) || !std::isfinite(body.sea.wind_m_s) ||
                !(body.sea.refractive_index > 1.0) || !std::isfinite(body.sea.refractive_index)) {
                fail(sctx, "wind_m_s must not be negative and refractive_index must be above 1");
            }
        }
        if (const toml::table* aurora = (*t)["aurora"].as_table()) {
            const std::string actx = ctx + " aurora";
            if (body.kind != BodyKind::Planet || body.shape) {
                fail(ctx, "only ellipsoidal planets can have an aurora");
            }
            // One model per body; only Jupiter's oval takes more fields.
            const size_t fields = aurora->contains("jovian_oval")
                ? 1 + (aurora->contains("footprints") ? 1u : 0u) + (aurora->contains("flux_tubes") ? 1u : 0u)
                : 1;
            if (aurora->size() != fields) fail(actx, "takes one aurora model");
            const auto has_radii = [&](double equatorial_km, double polar_km) {
                return std::abs(body.equatorial_radius_km - equatorial_km) <= 1.0 &&
                       std::abs(body.equatorial_radius_b_km - equatorial_km) <= 1.0 &&
                       std::abs(body.polar_radius_km - polar_km) <= 1.0;
            };
            // The models described by a flag, valid only on their own body.
            struct AuroraFlag {
                const char* key;
                AuroraModel model;
                double equatorial_km, polar_km;
            };
            static constexpr AuroraFlag kAuroraFlags[] = {
                {"saturn_oval", AuroraModel::Saturn, 60268.0, 54364.0}, // one bar
                {"europa_visible", AuroraModel::Europa, 1560.8, 1560.8},
                {"io_visible", AuroraModel::Io, 1821.49, 1821.49},
                {"callisto_visible", AuroraModel::Callisto, 2410.3, 2410.3},
                {"mars_visible", AuroraModel::Mars, 3396.19, 3376.20},
            };
            const auto flag = std::find_if(std::begin(kAuroraFlags), std::end(kAuroraFlags),
                                           [&](const AuroraFlag& f) { return aurora->contains(f.key); });
            // And those with a map of their own.
            static constexpr AuroraFlag kAuroraMaps[] = {
                {"ganymede_map", AuroraModel::Ganymede, 2631.2, 2631.2},
                {"uranus_map", AuroraModel::Uranus, 25559.0, 24973.0},
                {"neptune_map", AuroraModel::Neptune, 24764.0, 24341.0},
            };
            const auto map_model = std::find_if(std::begin(kAuroraMaps), std::end(kAuroraMaps),
                                                [&](const AuroraFlag& f) { return aurora->contains(f.key); });
            std::string error;
            if (flag != std::end(kAuroraFlags)) {
                const auto enabled = (*aurora)[flag->key].value<bool>();
                if (!enabled) fail(actx, std::string(flag->key) + " must be a boolean");
                if (*enabled && !has_radii(flag->equatorial_km, flag->polar_km))
                    fail(actx, std::string(flag->key) + " requires the body's reference radii");
                if (*enabled) body.aurora.model = flag->model;
            } else if (map_model != std::end(kAuroraMaps)) {
                if (!has_radii(map_model->equatorial_km, map_model->polar_km))
                    fail(actx, std::string(map_model->key) + " requires the body's reference radii");
                auto map = std::make_shared<AuroraMap>();
                if (!map->load(m_asset_root / get_string(*aurora, map_model->key, actx), &error)) fail(actx, error);
                body.aurora.model = map_model->model;
                body.aurora.map = map;
            } else if (aurora->contains("jovian_oval")) {
                auto oval = std::make_shared<JovianAurora>();
                if (!oval->load(m_asset_root / get_string(*aurora, "jovian_oval", actx), &error)) fail(actx, error);
                if (aurora->contains("footprints")) {
                    if (!has_radii(71492.0, 66854.0)) fail(actx, "footprints require Jupiter's one-bar radii");
                    if (!oval->load_footprints(m_asset_root / get_string(*aurora, "footprints", actx), &error)) fail(actx, error);
                }
                if (aurora->contains("flux_tubes")) {
                    if (!aurora->contains("footprints")) fail(actx, "flux_tubes require footprints");
                    if (!oval->load_flux_tubes(m_asset_root / get_string(*aurora, "flux_tubes", actx), &error)) fail(actx, error);
                }
                body.aurora.model = AuroraModel::Jupiter;
                body.aurora.jovian = oval;
            } else {
                if (aurora->contains("footprints")) fail(actx, "footprints require jovian_oval");
                if (aurora->contains("flux_tubes")) fail(actx, "flux_tubes require jovian_oval");
                auto kp = std::make_shared<KpRecord>();
                if (!kp->load(m_asset_root / get_string(*aurora, "kp", actx), &error)) fail(actx, error);
                body.aurora.model = AuroraModel::Earth;
                body.aurora.kp = kp;
            }
        }
        if (const toml::table* field = (*t)["magnetic_field"].as_table()) {
            const std::string mctx = ctx + " magnetic_field";
            const bool synoptic = field->contains("synoptic");
            const toml::table* dipole = (*field)["dipole"].as_table();
            const toml::table* loop = (*field)["companion_loop"].as_table();
            if (!(body.kind == BodyKind::Planet || ((synoptic || dipole || loop) && body.kind == BodyKind::Star)) ||
                body.shape || (dipole && loop)) {
                fail(ctx, "only ellipsoidal planets, and stars with synoptic maps, a dipole or a companion loop, can have "
                          "a magnetic field");
            }
            auto model = std::make_shared<MagneticField>();
            std::string error;
            BodyMagneticField& m = body.magnetic_field;
            if (dipole) {
                const std::string dctx = mctx + " dipole";
                for (const char* key : {"coefficients", "coefficients_by_year", "synoptic", "parent_field",
                                        "open_latitudes_deg", "flip_pole", "longitude_offset_deg", "prime_meridian_deg"}) {
                    if (field->contains(key)) {
                        fail(dctx, std::string("is in the star's own frame and takes no ") + key);
                    }
                }
                ZdiDipole z;
                z.body = static_cast<int>(out.bodies.size());
                z.polar_g = get_double(*dipole, "polar_g", dctx);
                z.tilt_deg = get_double(*dipole, "tilt_deg", dctx);
                z.phase = get_double(*dipole, "phase", dctx);
                z.phase_zero_jd = get_double(*dipole, "phase_zero_jd", dctx);
                z.period_days = get_double(*dipole, "period_days", dctx);
                const std::string visible = get_string(*dipole, "visible_pole", dctx);
                z.visible_pole_positive = visible == "positive";
                if (!(z.polar_g > 0.0) || z.tilt_deg < 0.0 || z.tilt_deg > 90.0 || !(z.period_days > 0.0) ||
                    (visible != "positive" && visible != "negative")) {
                    fail(dctx, "needs polar_g > 0, tilt_deg in 0..90, period_days > 0 and visible_pole positive or negative");
                }
                // A synchronous star turns with its orbit, checked once the bodies are placed.
                if (body.synchronous_with < 0 && std::abs(body.pm_rate_deg_per_day * z.period_days - 360.0) > 1e-6) {
                    fail(dctx, "the star's prime_meridian_deg must turn once in period_days");
                }
                m_zdi_dipoles.push_back(z);
                // A placeholder until the dipole is placed, after all bodies are read.
                model->set_coefficient(false, 1, 0, 1.0);
            } else if (loop) {
                const std::string lctx = mctx + " companion_loop";
                for (const char* key : {"coefficients", "coefficients_by_year", "synoptic", "parent_field", "l_shells",
                                        "open_latitudes_deg", "lines_per_shell", "flip_pole", "longitude_offset_deg",
                                        "prime_meridian_deg"}) {
                    if (field->contains(key)) {
                        fail(lctx, std::string("is an aligned dipole in the star's own frame and takes no ") + key);
                    }
                }
                CompanionLoop c;
                c.body = static_cast<int>(out.bodies.size());
                c.polar_g = get_double(*loop, "polar_g", lctx);
                double range[2];
                get_array(*loop, "l_range", lctx, range, 2, 2);
                c.l_min = range[0];
                c.l_max = range[1];
                if (!(c.polar_g > 0.0) || !(c.l_min > 1.0) || !(c.l_max > c.l_min)) {
                    fail(lctx, "needs polar_g > 0 and l_range from above 1 upward");
                }
                m_companion_loops.push_back(c);
                model->set_coefficient(false, 1, 0, 1.0); // a placeholder until the loop is placed
            } else if (synoptic) {
                for (const char* key : {"coefficients", "coefficients_by_year", "l_shells", "open_latitudes_deg",
                                        "parent_field", "lines_per_shell", "flip_pole", "longitude_offset_deg",
                                        "prime_meridian_deg"}) {
                    if (field->contains(key)) {
                        fail(mctx, std::string("synoptic maps are in Carrington longitude and take no ") + key);
                    }
                }
                auto series = std::make_shared<SynopticFieldSeries>();
                if (!series->load(m_asset_root / get_string(*field, "synoptic", mctx), &error)) {
                    fail(mctx, error);
                }
                m.source_surface = get_double(*field, "source_surface", mctx);
                if (!(m.source_surface > 1.0)) {
                    fail(mctx, "source_surface must be above 1 (radii)");
                }
                // Until the scene's first update, which also traces the lines once they are drawn.
                m.rotation = series->last_rotation();
                *model = series->at(m.rotation, m.source_surface);
                m.synoptic = series;
                m.outward_color = parse_color(*field, "outward_color", mctx, m.outward_color);
                m.inward_color = parse_color(*field, "inward_color", mctx, m.inward_color);
            } else if (field->contains("source_surface") || field->contains("surface_seeds") ||
                       field->contains("outward_color") || field->contains("inward_color")) {
                fail(mctx, "source_surface, surface_seeds and the open lines' colors go with synoptic");
            } else if (field->contains("coefficients_by_year")) {
                if (field->contains("coefficients")) {
                    fail(mctx, "takes coefficients or coefficients_by_year, not both");
                }
                auto series = std::make_shared<MagneticFieldSeries>();
                if (!series->load(m_asset_root / get_string(*field, "coefficients_by_year", mctx), &error)) {
                    fail(mctx, error);
                }
                // Until the scene's first update: the last epoch, which the maps are baked at.
                m.model_year = series->last_epoch();
                *model = series->at(m.model_year);
                m.series = series;
            } else if (!model->load(m_asset_root / get_string(*field, "coefficients", mctx), &error)) {
                fail(mctx, error);
            }
            m.reference_radius_km = get_double(*field, "reference_radius_km", mctx);
            if (!(m.reference_radius_km > 0.0)) {
                fail(mctx, "reference_radius_km must be positive");
            }
            m.color = parse_color(*field, "color", mctx, glm::vec3(0.72f, 0.78f, 1.0f));
            m.flip_pole = (*field)["flip_pole"].value<bool>().value_or(false);
            m.longitude_offset_deg = get_double_or(*field, "longitude_offset_deg", 0.0);
            if (field->contains("prime_meridian_deg")) {
                if (field->contains("longitude_offset_deg")) {
                    fail(mctx, "takes longitude_offset_deg or prime_meridian_deg, not both");
                }
                double meridian[2];
                get_array(*field, "prime_meridian_deg", mctx, meridian, 2, 2);
                m.own_prime_meridian = true;
                m.pm_w0_deg = meridian[0];
                m.pm_rate_deg_per_day = meridian[1];
            }
            FieldLineSettings settings;
            settings.max_radius = get_double_or(*field, "max_radius", settings.max_radius);
            if (const toml::array* shells = (*field)["l_shells"].as_array()) {
                settings.l_shells.clear();
                for (const toml::node& shell : *shells) {
                    const auto value = shell.value<double>();
                    if (!value || !(*value > 1.0)) {
                        fail(mctx, "l_shells must be numbers above 1");
                    }
                    settings.l_shells.push_back(*value);
                }
            }
            if (const toml::array* latitudes = (*field)["open_latitudes_deg"].as_array()) {
                for (const toml::node& latitude : *latitudes) {
                    const auto value = latitude.value<double>();
                    if (!value || !(*value > 0.0 && *value < 90.0)) {
                        fail(mctx, "open_latitudes_deg must be numbers between 0 and 90");
                    }
                    settings.open_latitudes_deg.push_back(*value);
                }
            }
            m.ambient_from_parent = (*field)["parent_field"].value<bool>().value_or(false);
            if (m.ambient_from_parent != !settings.open_latitudes_deg.empty() || (m.ambient_from_parent && m.series)) {
                fail(mctx, "parent_field goes with open_latitudes_deg (the lines that leave for the parent), and not with "
                           "coefficients_by_year");
            }
            settings.lines_per_shell = (*field)["lines_per_shell"].value<int>().value_or(settings.lines_per_shell);
            if (settings.lines_per_shell < 1 || !(settings.max_radius > 1.0)) {
                fail(mctx, "needs at least one line per shell and max_radius above 1");
            }
            settings.surface_equatorial = body.equatorial_radius_km / m.reference_radius_km;
            settings.surface_polar = body.polar_radius_km / m.reference_radius_km;
            if (synoptic) {
                settings.l_shells.clear();
                settings.surface_seeds = (*field)["surface_seeds"].value<int>().value_or(300);
                if (settings.surface_seeds < 1 || !(settings.max_radius > m.source_surface)) {
                    fail(mctx, "needs surface_seeds above 0 and max_radius beyond the source surface");
                }
            } else if (!dipole && !loop) { // a dipole's or a loop's lines come once it is placed
                m.lines = trace_field_lines(*model, settings);
            }
            m.line_settings = settings;
            m.model = model;
        }
        if (const toml::table* sphere = (*t)["magnetosphere"].as_table()) {
            const std::string mctx = ctx + " magnetosphere";
            BodyMagnetosphere& m = body.magnetosphere;
            const std::string model = get_string(*sphere, "model", mctx);
            if (model == "shue1998") {
                m.model = MagnetosphereModel::Shue1998;
            } else if (model == "joy2002") {
                m.model = MagnetosphereModel::Joy2002;
            } else if (model == "pressure_balance") {
                m.model = MagnetosphereModel::PressureBalance;
            } else if (model == "power_law") {
                m.model = MagnetosphereModel::PowerLaw;
                m.flaring = get_double_or(*sphere, "flaring", m.flaring);
                m.flaring_slope = get_double_or(*sphere, "flaring_slope", 0.0);
                m.shock_focus_radii = get_double_or(*sphere, "shock_focus_radii", 0.0);
                if (sphere->contains("standoff_at_1npa")) {
                    m.standoff_at_1npa = get_double(*sphere, "standoff_at_1npa", mctx);
                    m.compressibility = get_double(*sphere, "compressibility", mctx);
                    if (sphere->contains("standoff_radii")) {
                        fail(mctx, "takes standoff_at_1npa with compressibility, or standoff_radii, not both");
                    }
                } else {
                    m.standoff_radii = get_double(*sphere, "standoff_radii", mctx);
                }
                if (sphere->contains("shock_at_1npa")) {
                    m.shock_at_1npa = get_double(*sphere, "shock_at_1npa", mctx);
                    m.shock_compressibility = get_double(*sphere, "shock_compressibility", mctx);
                }
                if (sphere->contains("center_offset_radii")) {
                    double offset[3];
                    get_array(*sphere, "center_offset_radii", mctx, offset, 3, 3);
                    m.center_offset_radii = glm::dvec3(offset[0], offset[1], offset[2]);
                }
                if (!(m.flaring > 0.0) || !(m.standoff_at_1npa > 0.0 ? m.compressibility > 1.0 : m.standoff_radii > 0.0) ||
                    (m.shock_at_1npa > 0.0 && !(m.shock_compressibility > 1.0)) || m.shock_at_1npa < 0.0 ||
                    m.shock_focus_radii < 0.0) {
                    fail(mctx, "needs a positive flaring and standoff, and compressibilities above 1");
                }
            } else if (model == "tabulated") {
                m.model = MagnetosphereModel::Tabulated;
                auto table = std::make_shared<BoundaryTable>();
                std::string error;
                if (!table->load(m_asset_root / get_string(*sphere, "boundaries", mctx), &error)) {
                    fail(mctx, error);
                }
                m.boundaries = table;
                m.standoff_scale = get_double_or(*sphere, "standoff_scale", 1.0);
                m.shock_scale = get_double_or(*sphere, "shock_scale", 1.0);
                if (!body.magnetic_field.model || !(m.standoff_scale > 0.0) || !(m.shock_scale > 0.0)) {
                    fail(mctx, "a tabulated model needs the body's magnetic_field (after it in the file) and positive scales");
                }
            } else if (model == "heliosphere") {
                m.model = MagnetosphereModel::Heliosphere;
                double nose[2];
                get_array(*sphere, "nose_ecliptic_deg", mctx, nose, 2, 2);
                const double lon = nose[0] * kDegToRad;
                const double lat = nose[1] * kDegToRad;
                // The ecliptic's x axis is ICRF's; its pole is ecliptic_pole_icrf().
                const glm::dvec3 north = ecliptic_pole_icrf();
                const glm::dvec3 x(1.0, 0.0, 0.0);
                m.nose_icrf = std::cos(lat) * (std::cos(lon) * x + std::sin(lon) * glm::cross(north, x)) + std::sin(lat) * north;
                m.standoff_radii = get_double(*sphere, "standoff_radii", mctx);
                m.shock_standoff_ratio = 0.75;
                m.shock_eccentricity = 0.0;
                if (!(m.standoff_radii > 0.0)) {
                    fail(mctx, "standoff_radii must be positive");
                }
            } else {
                fail(mctx, "model must be \"shue1998\", \"joy2002\", \"pressure_balance\", \"power_law\", \"tabulated\" or "
                           "\"heliosphere\"");
            }
            m.radius_km = get_double_or(*sphere, "radius_km", body.equatorial_radius_km);
            m.aberration = (*sphere)["aberration"].value<bool>().value_or(false);
            m.tail_radii = get_double_or(*sphere, "tail_radii", m.tail_radii);
            m.flare_end_radii = get_double_or(*sphere, "flare_end_radii", 0.0);
            m.shock_standoff_ratio = get_double_or(*sphere, "shock_standoff_ratio", m.shock_standoff_ratio);
            m.shock_eccentricity = get_double_or(*sphere, "shock_eccentricity", m.shock_eccentricity);
            m.color = parse_color(*sphere, "color", mctx, m.color);
            m.shock_color = parse_color(*sphere, "shock_color", mctx, m.shock_color);
            if (m.model == MagnetosphereModel::PressureBalance) {
                m.surface_field_nt = get_double(*sphere, "surface_field_nt", mctx);
                m.compressibility = get_double_or(*sphere, "compressibility", m.compressibility);
                m.flaring = get_double_or(*sphere, "flaring", m.flaring);
                if (!(m.surface_field_nt > 0.0) || !(m.compressibility > 1.0) || !(m.flaring > 0.0)) {
                    fail(mctx, "needs a positive surface_field_nt and flaring, and compressibility above 1");
                }
            }
            const bool heliosphere = m.model == MagnetosphereModel::Heliosphere;
            if (!(m.radius_km > 0.0) || !(m.tail_radii > 0.0) || m.flare_end_radii < 0.0 ||
                !(m.shock_standoff_ratio > 0.0) || (m.shock_standoff_ratio > 1.0) == heliosphere ||
                m.shock_eccentricity < 0.0) {
                fail(mctx, "radius_km and tail_radii must be positive, shock_standoff_ratio above 1 "
                           "(below 1 for the heliosphere's termination shock)");
            }
            m.typical = parse_solar_wind(*sphere, m, m.typical, mctx);
            if (sphere->contains("solar_wind")) {
                auto record = std::make_shared<SolarWindRecord>();
                std::string error;
                if (!record->load(m_asset_root / get_string(*sphere, "solar_wind", mctx), &error)) {
                    fail(mctx, error);
                }
                m.record = record;
            }
        }
        if (const toml::table* maps = (*t)["magnetic_map"].as_table()) {
            const std::string mctx = ctx + " magnetic_map";
            if (body.kind != BodyKind::Planet || body.shape) {
                fail(ctx, "only ellipsoidal planets can have a magnetic map");
            }
            const auto load_map = [&](const char* key) {
                auto map = std::make_shared<FieldMap>();
                std::string error;
                if (!map->load(m_asset_root / get_string(*maps, key, mctx), &error)) {
                    fail(mctx, error);
                }
                return map;
            };
            body.magnetic_map.surface = load_map("surface");
            if (maps->contains("deep")) {
                body.magnetic_map.deep = load_map("deep");
            }
            if (maps->contains("crust")) {
                body.magnetic_map.crust = load_map("crust");
            }
        }
        // [[bodies.dark_spots]]: vortices that come and go (see DarkSpot).
        if (const toml::array* spots = (*t)["dark_spots"].as_array()) {
            if (body.kind == BodyKind::Star || body.kind == BodyKind::BlackHole ||
                spots->size() > static_cast<size_t>(kMaxDarkSpots)) {
                fail(ctx, "only an ellipsoidal planet can have dark spots, at most 4");
            }
            for (const toml::node& node : *spots) {
                const toml::table* s = node.as_table();
                if (!s) {
                    fail(ctx, "dark_spots must be tables");
                }
                DarkSpot spot;
                spot.name = get_string(*s, "name", ctx);
                const std::string sctx = ctx + " dark spot '" + spot.name + "'";
                const toml::array* year_list = (*s)["years"].as_array();
                const size_t n = year_list ? year_list->size() : 0;
                if (n == 0) {
                    fail(sctx, "needs years");
                }
                std::vector<double> years(n), lat(n), ew(n), ns(n), blue(n), green(n);
                get_array(*s, "years", sctx, years.data(), n, n);
                get_array(*s, "planetographic_lat_deg", sctx, lat.data(), n, n);
                get_array(*s, "east_west_km", sctx, ew.data(), n, n);
                get_array(*s, "north_south_km", sctx, ns.data(), n, n);
                get_array(*s, "contrast_blue", sctx, blue.data(), n, n);
                get_array(*s, "contrast_green", sctx, green.data(), n, n);
                const double red_share = get_double(*s, "red_share", sctx);
                const double flattening = body.polar_radius_km / body.equatorial_radius_km;
                for (size_t k = 0; k < n; ++k) {
                    DarkSpotSample sample;
                    sample.t_tdb = tdb_from_julian_year(years[k]);
                    if (k > 0 && sample.t_tdb <= spot.samples.back().t_tdb) {
                        fail(sctx, "years must ascend");
                    }
                    sample.lat_rad = std::atan(flattening * flattening * std::tan(lat[k] * kDegToRad));
                    sample.east_west_km = ew[k];
                    sample.north_south_km = ns[k];
                    sample.contrast = glm::dvec3(red_share * green[k], green[k], blue[k]);
                    if (!(ew[k] > 0.0 && ns[k] > 0.0)) {
                        fail(sctx, "needs positive widths");
                    }
                    spot.samples.push_back(sample);
                }
                if (!parse_utc(get_string(*s, "anchor", sctx).c_str(), &spot.anchor_tdb)) {
                    fail(sctx, "anchor must be a date (UTC)");
                }
                spot.anchor_east_lon_rad = get_double(*s, "anchor_east_lon_deg", sctx) * kDegToRad;
                spot.drift_m_s = get_double(*s, "drift_m_s", sctx);
                spot.display_gain = get_double_or(*s, "display_gain", 1.0);
                const auto read_span = [&](const char* key, double* from, double* to) {
                    const toml::array* span = (*s)[key].as_array();
                    double ends[2] = {0.0, 0.0};
                    for (size_t e = 0; e < 2; ++e) {
                        const std::optional<std::string> date =
                            span && span->size() == 2 ? (*span)[e].value<std::string>() : std::nullopt;
                        if (!date || !parse_utc(date->c_str(), &ends[e])) {
                            fail(sctx, std::string(key) + " must be two dates (UTC)");
                        }
                    }
                    if (!(ends[1] > ends[0])) {
                        fail(sctx, std::string(key) + " must end after it starts");
                    }
                    *from = ends[0];
                    *to = ends[1];
                };
                read_span("fade_in", &spot.fade_in_from_tdb, &spot.fade_in_to_tdb);
                read_span("fade_out", &spot.fade_out_from_tdb, &spot.fade_out_to_tdb);
                body.dark_spots.push_back(std::move(spot));
            }
        }

        if (const toml::array* plumes = (*t)["plumes"].as_array()) {
            if (body.kind != BodyKind::Planet || body.shape) {
                fail(ctx, "only ellipsoidal planets and moons can have plumes");
            }
            for (const toml::node& node : *plumes) {
                const toml::table* p = node.as_table();
                if (!p) {
                    fail(ctx, "plumes must be tables");
                }
                body.plumes.push_back(parse_plume(*p, ctx));
            }
        }
        if (const toml::array* impacts = (*t)["impacts"].as_array()) {
            if (body.kind != BodyKind::Planet || body.shape) {
                fail(ctx, "only ellipsoidal planets and moons can have impacts");
            }
            if (static_cast<int>(impacts->size()) > kImpactSiteLimit) {
                fail(ctx, "too many impacts");
            }
            for (const toml::node& node : *impacts) {
                const toml::table* p = node.as_table();
                if (!p) {
                    fail(ctx, "impacts must be tables");
                }
                body.impacts.push_back(parse_impact(*p, ctx));
            }
        }
        if (const toml::table* c = (*t)["comet"].as_table()) {
            const std::string comet_ctx = ctx + " comet";
            const bool around_star = body.parent >= 0 && out.bodies[static_cast<size_t>(body.parent)].kind == BodyKind::Star;
            if (body.kind != BodyKind::Planet || (body.parent != 0 && !around_star)) {
                fail(comet_ctx, "a comet must be a child of a star or of the root (the sun, or the planet the scene is centered on)");
            }
            Body::Comet& comet = body.comet;
            comet.enabled = true;
            double magnitude[2];
            get_array(*c, "magnitude_m1_k1", comet_ctx, magnitude, 2, 2);
            comet.m1 = magnitude[0];
            comet.k1 = magnitude[1];
            comet.dust_only = (*c)["dust_only"].value<bool>().value_or(false);
            if (const toml::array* span = (*c)["bound_tail_release"].as_array()) {
                if (!comet.dust_only || span->size() != 2 || !span->get_as<std::string>(0) || !span->get_as<std::string>(1) ||
                    !parse_date(span->get_as<std::string>(0)->get().c_str(), Calendar::Gregorian, &comet.bound_tail_from_tdb) ||
                    !parse_date(span->get_as<std::string>(1)->get().c_str(), Calendar::Gregorian, &comet.bound_tail_to_tdb) ||
                    comet.bound_tail_to_tdb <= comet.bound_tail_from_tdb) {
                    fail(comet_ctx, "bound_tail_release: two dates in order, for a dust_only comet");
                }
                comet.bound_tail = true;
            }
            if (!comet.dust_only) {
                comet.ion_tail_diameter_km = get_double(*c, "ion_tail_diameter_km", comet_ctx);
                comet.ion_tail_length_km = get_double(*c, "ion_tail_length_km", comet_ctx);
            }
            comet.solar_wind_km_s = get_double_or(*c, "solar_wind_km_s", comet.solar_wind_km_s);
            if ((!comet.dust_only && (comet.ion_tail_diameter_km <= 0.0 || comet.ion_tail_length_km <= 0.0)) ||
                comet.solar_wind_km_s <= 0.0) {
                fail(comet_ctx, "ion tail sizes and the solar wind speed must be positive");
            }
            comet.dust_tail_days = get_double_or(*c, "dust_tail_days", comet.dust_tail_days);
            comet.dust_speed_km_s = get_double_or(*c, "dust_speed_km_s", comet.dust_speed_km_s);
            if (c->contains("dust_beta_range")) {
                double range[2];
                get_array(*c, "dust_beta_range", comet_ctx, range, 2, 2);
                comet.dust_beta_min = range[0];
                comet.dust_beta_max = range[1];
            }
            if (comet.dust_tail_days <= 0.0 || comet.dust_speed_km_s < 0.0 || comet.dust_beta_min <= 0.0 ||
                comet.dust_beta_max <= comet.dust_beta_min || comet.dust_beta_max >= 1.0) {
                fail(comet_ctx, "dust: positive span and speed, 0 < beta min < beta max < 1");
            }
            comet.coma_color = parse_color(*c, "coma_color", comet_ctx, comet.coma_color);
            comet.dust_color = parse_color(*c, "dust_color", comet_ctx, comet.dust_color);
            comet.ion_tail_color = parse_color(*c, "ion_tail_color", comet_ctx, comet.ion_tail_color);
        }

        if (const toml::table* orbit = (*t)["orbit"].as_table()) {
            if (body.parent < 0) {
                fail(ctx, "the root body cannot have an orbit");
            }
            m_current_body = static_cast<int>(out.bodies.size());
            body.motion = parse_motion(*orbit, ctx + " orbit", &out.bodies[static_cast<size_t>(body.parent)]);
            if ((*orbit)["body_fixed"].value<bool>().value_or(false)) {
                // States in the parent's body-fixed frame (a lander on a comet), turned by the
                // parent's own rotation model, so that the path stays on the drawn surface.
                const Body& parent = out.bodies[static_cast<size_t>(body.parent)];
                auto rotation = std::make_shared<Body>();
                rotation->pole_ra = parent.pole_ra;
                rotation->pole_dec = parent.pole_dec;
                rotation->pm_w0_deg = parent.pm_w0_deg;
                rotation->pm_rate_deg_per_day = parent.pm_rate_deg_per_day;
                rotation->pm_accel_deg_per_day2 = parent.pm_accel_deg_per_day2;
                rotation->pole_rate_deg_per_century = parent.pole_rate_deg_per_century;
                rotation->nut_prec_ra = parent.nut_prec_ra;
                rotation->nut_prec_dec = parent.nut_prec_dec;
                rotation->nut_prec_pm = parent.nut_prec_pm;
                rotation->free_precession = parent.free_precession;
                rotation->spin_table = parent.spin_table;
                std::vector<glm::dvec3> angles;
                if (parent.nut_prec_source >= 0) {
                    angles = out.bodies[static_cast<size_t>(parent.nut_prec_source)].nut_prec_angles;
                }
                body.motion = std::make_unique<BodyFixedMotion>(
                    std::move(body.motion),
                    [rotation, angles](double t) { return body_rotation(*rotation, angles, t); });
            }
            // `scale` applies to the whole motion (fallback included).
            if (orbit->contains("scale")) {
                const double scale = get_double(*orbit, "scale", ctx);
                body.motion = std::make_unique<ScaledMotion>(std::move(body.motion), scale);
                // A pair split around its barycenter: the scale is -m_other / m_total
                // (or m_other / m_total), so the orbit's total GM gives the body's own.
                const double pair_gm = get_double_or(*orbit, "gm_km3_s2", 0.0);
                if (body.body_gm_km3_s2 <= 0.0 && pair_gm > 0.0 && std::abs(scale) < 1.0 &&
                    body.kind != BodyKind::Ghost) {
                    body.body_gm_km3_s2 = pair_gm * (1.0 - std::abs(scale));
                }
            }
        } else if (body.parent >= 0) {
            fail(ctx, "bodies with a parent need an [orbit]");
        }

        if (body.neutron_star) {
            const double m = body.body_gm_km3_s2 / (kSpeedOfLightKmS * kSpeedOfLightKmS);
            const double r = body.equatorial_radius_km;
            if (body.kind != BodyKind::Star || !(m > 0.0 && r > 3.0 * m && std::isfinite(r)) ||
                r != body.equatorial_radius_b_km || r != body.polar_radius_km ||
                body.pulsation || t->contains("roche") || body.shape) {
                fail(ctx, "neutron_star needs a spherical star with known mass and radius outside 3 GM/c^2");
            }
        }
        if (const toml::table* disk = (*t)["accretion_disk"].as_table()) {
            // The gainer turns with its donor (synchronous_with, set once every body is loaded).
            if (t->contains("roche") || t->contains("point_at") || t->contains("pole_ra_dec_deg") ||
                t->contains("prime_meridian_deg") || body.free_precession.enabled || body.spin_table) {
                fail(ctx, "accretion_disk supplies the gainer's shape and orientation, replacing roche, point_at, "
                          "pole_ra_dec_deg, prime_meridian_deg, free_precession and spin_table");
            }
            parse_accretion_disk(*disk, ctx + " accretion_disk", body);
        } else if (t->contains("accretion_disk")) {
            fail(ctx, "accretion_disk must be a table");
        }

        if (!body.nut_prec_ra.empty() || !body.nut_prec_dec.empty() || !body.nut_prec_pm.empty()) {
            // The angles come from the nearest ancestor that defines them (or the body itself).
            const size_t count = std::max({body.nut_prec_ra.size(), body.nut_prec_dec.size(), body.nut_prec_pm.size()});
            int source = body.nut_prec_angles.empty() ? body.parent : static_cast<int>(out.bodies.size());
            while (source >= 0 && source != static_cast<int>(out.bodies.size()) &&
                   out.bodies[static_cast<size_t>(source)].nut_prec_angles.empty()) {
                source = out.bodies[static_cast<size_t>(source)].parent;
            }
            const size_t available = source < 0 ? 0
                                     : source == static_cast<int>(out.bodies.size())
                                         ? body.nut_prec_angles.size()
                                         : out.bodies[static_cast<size_t>(source)].nut_prec_angles.size();
            if (count > available) {
                fail(ctx, "nut_prec terms need as many nut_prec_angles (on the body or an ancestor)");
            }
            body.nut_prec_source = source;
        }

        index_of[body.name] = static_cast<int>(out.bodies.size());
        out.bodies.push_back(std::move(body));
    }

    for (const auto& [pulsar, axis_body] : m_pulsar_axes) {
        const int k = out.find(axis_body);
        if (k < 0 || !out.bodies[static_cast<size_t>(k)].motion) {
            fail("body '" + out.bodies[static_cast<size_t>(pulsar)].name + "' pulsar",
                 "spin_axis_orbit_normal needs a body with an orbit");
        }
        Body& body = out.bodies[static_cast<size_t>(pulsar)];
        body.pulsar.spin_axis_orbit_of = k;
        auto& prec = body.pulsar.precession;
        if (prec.enabled) {
            const Body& companion = out.bodies[static_cast<size_t>(k)];
            const MotionSource* motion = body.motion.get();
            if (const auto* scaled = dynamic_cast<const ScaledMotion*>(motion)) {
                motion = &scaled->inner();
            }
            const auto* timing = dynamic_cast<const PostKeplerianMotion*>(motion);
            const std::string ctx = "body '" + body.name + "' geodetic_precession";
            if (!timing || k == pulsar || companion.parent != body.parent ||
                !(body.body_gm_km3_s2 > 0.0 && companion.body_gm_km3_s2 > 0.0)) {
                fail(ctx, "needs a post_keplerian pulsar orbit and a massive sibling companion");
            }
            const auto& orbit = timing->orbit();
            prec.rate_rad_s = geodetic_precession_rate(body.body_gm_km3_s2, companion.body_gm_km3_s2,
                                                      orbit.period_s, orbit.elements.e);
            prec.axis_icrf = glm::normalize(visual_orbit_frame(orbit.elements)[2]);
            const glm::dvec3 away = unit_from_ra_dec(orbit.elements.ra_deg * kDegToRad,
                                                    orbit.elements.dec_deg * kDegToRad);
            const glm::dvec3 x = away - glm::dot(away, prec.axis_icrf) * prec.axis_icrf;
            if (!(glm::length(x) > 1e-10) || !std::isfinite(prec.rate_rad_s)) {
                fail(ctx, "needs a finite precession rate and an orbit inclined to the sky");
            }
            prec.x_icrf = glm::normalize(x);
        }
    }

    if (const toml::table* nbody = root["nbody"].as_table()) {
        parse_nbody(*nbody, out);
    } else if (!m_nbody_bodies.empty()) {
        fail("scene", "bodies with orbit type \"nbody\" need an [nbody] section");
    }
    for (const RocheSpec& spec : m_roche_stars) {
        build_roche_star(spec, out);
    }
    for (const auto& [gainer, name] : m_accretion_companions) {
        const int donor = out.find(name);
        if (donor < 0 || !out.bodies[static_cast<size_t>(donor)].roche ||
            out.bodies[static_cast<size_t>(donor)].synchronous_with != gainer) {
            fail("body '" + out.bodies[static_cast<size_t>(gainer)].name + "' accretion_disk",
                 "companion must be a Roche-lobe donor paired with this gainer");
        }
        out.bodies[static_cast<size_t>(gainer)].synchronous_with = donor;
    }

    // Frames: frames[0] is always inertial around the root.
    out.frames.push_back({out.bodies[0].name + "-centered (ICRF)", DisplayFrame::Type::Inertial, 0, -1, -1});
    if (const toml::array* frames = root["frames"].as_array()) {
        for (const auto& node : *frames) {
            const toml::table* t = node.as_table();
            if (!t) {
                fail("frames", "entries must be tables");
            }
            DisplayFrame f;
            f.name = get_string(*t, "name", "frames");
            const std::string ctx = "frame '" + f.name + "'";
            const std::string type = get_string(*t, "type", ctx);
            if (type == "inertial") {
                f.type = DisplayFrame::Type::Inertial;
                f.origin = body_ref(out, *t, "origin", ctx, false);
                if (const std::string up = get_string_or(*t, "up", ""); !up.empty()) {
                    f.up_icrf = parse_up(out, up, ctx, 0.0);
                }
            } else if (type == "rotating") {
                f.type = DisplayFrame::Type::Rotating;
                f.primary = body_ref(out, *t, "primary", ctx, true);
                f.secondary = body_ref(out, *t, "secondary", ctx, false);
                f.origin = t->contains("origin") ? body_ref(out, *t, "origin", ctx, false) : f.secondary;
            } else if (type == "body_fixed") {
                f.type = DisplayFrame::Type::BodyFixed;
                f.origin = body_ref(out, *t, "origin", ctx, false);
            } else {
                fail(ctx, "type must be \"inertial\", \"rotating\" or \"body_fixed\"");
            }
            f.trail_history_days = get_double_or(*t, "trail_history_days", 0.0);
            if (f.trail_history_days < 0.0) {
                fail(ctx, "trail_history_days must not be negative");
            }
            out.frames.push_back(f);
        }
    }

    if (const toml::array* markers = root["markers"].as_array()) {
        for (const auto& node : *markers) {
            const toml::table* t = node.as_table();
            if (!t) {
                fail("markers", "entries must be tables");
            }
            Marker m;
            m.name = get_string(*t, "name", "markers");
            const std::string ctx = "marker '" + m.name + "'";
            if (get_string(*t, "type", ctx) != "lagrange") {
                fail(ctx, "type must be \"lagrange\"");
            }
            m.point = static_cast<int>(get_double(*t, "point", ctx));
            if (m.point != 1 && m.point != 2) {
                fail(ctx, "point must be 1 or 2");
            }
            m.primary = body_ref(out, *t, "primary", ctx, true);
            m.secondary = body_ref(out, *t, "secondary", ctx, false);
            m.mass_ratio = get_double(*t, "mass_ratio", ctx);
            out.markers.push_back(m);
        }
    }

    auto frame_ref = [&](const toml::table& t, const std::string& ctx) {
        const std::string name = get_string(t, "frame", ctx);
        for (size_t i = 0; i < out.frames.size(); ++i) {
            if (out.frames[i].name == name) {
                return static_cast<int>(i);
            }
        }
        fail(ctx, "unknown frame '" + name + "'");
    };

    // Belts come before the events, which may name them.
    if (const toml::array* belts = root["belts"].as_array()) {
        for (size_t k = 0; k < belts->size(); ++k) {
            const toml::table* t = (*belts)[k].as_table();
            const std::string ctx = "belts[" + std::to_string(k) + "]";
            if (!t) {
                fail(ctx, "must be a table");
            }
            SceneBelt belt;
            belt.name = get_string(*t, "name", ctx);
            belt.color = parse_color(*t, "color", ctx, glm::vec3(1.0f));
            belt.brightness = get_double_or(*t, "brightness", 1.0);
            belt.point_size_px = get_double_or(*t, "point_size_px", 1.5);
            if (belt.brightness < 0.0 || belt.point_size_px <= 0.0) {
                fail(ctx, "brightness must not be negative, point_size_px must be positive");
            }
            load_belt(get_string(*t, "file", ctx), ctx, belt);
            out.belts.push_back(std::move(belt));
        }
    }

    if (const toml::table* swarm = root["boulders"].as_table()) {
        out.boulders.primary = body_ref(out, *swarm, "primary", "boulders", false);
        load_boulders(get_string(*swarm, "file", "boulders"), out.boulders);
    }

    if (const toml::array* events = root["events"].as_array()) {
        for (const auto& node : *events) {
            const toml::table* t = node.as_table();
            if (!t) {
                fail("events", "entries must be tables");
            }
            SceneEvent e;
            e.name = get_string(*t, "name", "events");
            const std::string ctx = "event '" + e.name + "'";
            e.t_tdb = parse_event_time(*t, ctx, out.calendar);
            e.focus = t->contains("focus") ? body_ref(out, *t, "focus", ctx, false) : -1;
            e.warp = get_double_or(*t, "warp", 0.0);
            e.distance_km = get_double_or(*t, "distance_km", 0.0);
            e.frame = t->contains("frame") ? frame_ref(*t, ctx) : -1;
            if (t->contains("from_orbit_normal")) {
                e.from_orbit_normal = body_ref(out, *t, "from_orbit_normal", ctx, false);
                if (!out.bodies[static_cast<size_t>(e.from_orbit_normal)].motion) {
                    fail(ctx, "from_orbit_normal needs a body with an orbit");
                }
            }
            if (t->contains("from_body")) {
                // A scene centered on a planet has no Sun body; its direction is known all the same.
                if (get_string(*t, "from_body", ctx) == "Sun" && out.find("Sun") < 0) {
                    e.from_sun = true;
                } else {
                    e.from_body = body_ref(out, *t, "from_body", ctx, false);
                }
                if (e.focus < 0 || e.from_body == e.focus || e.from_orbit_normal >= 0) {
                    fail(ctx, "from_body needs a focus (other than itself) and no from_orbit_normal");
                }
            }
            e.from_earth = (*t)["from_earth"].value<bool>().value_or(false);
            if (e.from_earth && (e.focus < 0 || e.from_body >= 0 || e.from_sun || e.from_orbit_normal >= 0 ||
                                 t->contains("elevation_deg") || t->contains("flyby") ||
                                 (e.frame >= 0 && out.frames[static_cast<size_t>(e.frame)].type !=
                                                      DisplayFrame::Type::Inertial))) {
                fail(ctx, "from_earth needs a focus, an inertial frame and no other viewing direction or flyby");
            }
            if (t->contains("flyby")) {
                e.flyby = body_ref(out, *t, "flyby", ctx, false);
                if (e.focus < 0 || e.flyby == e.focus) {
                    fail(ctx, "flyby needs a focus (other than itself)");
                }
            }
            e.phase_deg = get_double_or(*t, "phase_deg", 0.0);
            if (e.phase_deg != 0.0 && e.from_body < 0 && !e.from_sun) {
                fail(ctx, "phase_deg needs from_body");
            }
            if (t->contains("elevation_deg")) {
                e.elevation_deg = get_double(*t, "elevation_deg", ctx);
                if (e.focus < 0 || e.from_orbit_normal >= 0 || std::abs(e.elevation_deg) > 90.0) {
                    fail(ctx, "elevation_deg needs a focus, no from_orbit_normal and |elevation| <= 90");
                }
            }
            e.fov_deg = get_double_or(*t, "fov_deg", 45.0);
            if (!std::isfinite(e.fov_deg) || e.fov_deg < 0.1 || e.fov_deg > 120.0) {
                fail(ctx, "fov_deg must be finite and between 0.1 and 120");
            }
            if (t->contains("observer")) {
                e.observer = body_ref(out, *t, "observer", ctx, false);
                if (e.focus < 0 || (e.focus == e.observer && !t->contains("aim_offset_km")) || e.from_body >= 0 || e.from_sun ||
                    e.from_earth || e.from_orbit_normal >= 0 || e.flyby >= 0 || t->contains("elevation_deg")) {
                    fail(ctx, "observer needs another focus and no other viewing direction or flyby");
                }
                if (t->contains("observer_offset_km")) {
                    double offset[3];
                    get_array(*t, "observer_offset_km", ctx, offset, 3, 3);
                    e.observer_offset_km = glm::dvec3(offset[0], offset[1], offset[2]);
                    if (!std::isfinite(glm::length(e.observer_offset_km))) {
                        fail(ctx, "observer_offset_km must be finite");
                    }
                }
                const Body& observer = out.bodies[static_cast<size_t>(e.observer)];
                if (observer.kind != BodyKind::Spacecraft &&
                    glm::length(e.observer_offset_km) < 1.1 * observer.equatorial_radius_km) {
                    fail(ctx, "observer_offset_km must clear the observer body by 10 percent of its radius");
                }
            } else if (t->contains("observer_offset_km")) {
                fail(ctx, "observer_offset_km needs observer");
            }
            if (t->contains("aim_offset_km")) {
                if (e.observer < 0) {
                    fail(ctx, "aim_offset_km needs observer");
                }
                double aim[3];
                get_array(*t, "aim_offset_km", ctx, aim, 3, 3);
                e.aim_offset_km = glm::dvec3(aim[0], aim[1], aim[2]);
            }
            e.observer_body_fixed = (*t)["observer_body_fixed"].value<bool>().value_or(false);
            if (e.observer_body_fixed && e.observer != e.focus) {
                fail(ctx, "observer_body_fixed needs observer to be the focus");
            }
            e.boulders_enhanced = (*t)["boulders_enhanced"].value<bool>().value_or(false);
            if (e.boulders_enhanced && !out.boulders.covers(e.t_tdb)) {
                fail(ctx, "boulders_enhanced needs boulder tracks covering the event");
            }
            e.corona_enhanced = (*t)["corona_enhanced"].value<bool>().value_or(false);
            e.disk_shifts = (*t)["disk_shifts"].value<bool>().value_or(true);
            e.dust_visible = (*t)["dust_visible"].value<bool>().value_or(false);
            e.nebula_infrared = (*t)["nebula_infrared"].value<bool>().value_or(false);
            e.disk_millimeter = (*t)["disk_millimeter"].value<bool>().value_or(false);
            e.disk_gas = (*t)["disk_gas"].value<bool>().value_or(false);
            if ((e.nebula_infrared ? 1 : 0) + (e.disk_millimeter ? 1 : 0) + (e.disk_gas ? 1 : 0) > 1) {
                fail(ctx, "nebula_infrared, disk_millimeter and disk_gas are different views");
            }
            e.disk_r2_scaled = (*t)["disk_r2_scaled"].value<bool>().value_or(false);
            if (e.disk_r2_scaled && (e.nebula_infrared || e.disk_millimeter || e.disk_gas)) {
                fail(ctx, "disk_r2_scaled applies to the scattered light");
            }
            e.jet_display_gain = get_double_or(*t, "jet_display_gain", 1.0);
            if (!(e.jet_display_gain >= 0.0 && e.jet_display_gain <= 1000.0)) {
                fail(ctx, "jet_display_gain must be in [0, 1000]");
            }
            e.disk_display_gain = get_double_or(*t, "disk_display_gain", 1.0);
            e.nebula_display_gain = get_double_or(*t, "nebula_display_gain", 1.0);
            if (!(e.disk_display_gain > 0.0 && e.disk_display_gain <= 100.0 && e.nebula_display_gain > 0.0 &&
                  e.nebula_display_gain <= 100.0)) {
                fail(ctx, "disk_display_gain and nebula_display_gain must be in (0, 100]");
            }
            e.aurora_visible = (*t)["aurora_visible"].value<bool>().value_or(false);
            e.aurora_ultraviolet = (*t)["aurora_ultraviolet"].value<bool>().value_or(false);
            e.aurora_infrared = (*t)["aurora_infrared"].value<bool>().value_or(false);
            e.magnetic_lines = (*t)["magnetic_lines"].value<bool>().value_or(false);
            e.flux_tubes = (*t)["flux_tubes"].value<bool>().value_or(false);
            e.habitable_zone = (*t)["habitable_zone"].value<bool>().value_or(false);
            if (const toml::node* spheres = t->get("magnetosphere")) {
                const toml::array* list = spheres->as_array();
                if (!list) {
                    fail(ctx, "magnetosphere must be an array of tables");
                }
                for (const auto& sphere_node : *list) {
                    const toml::table* st = sphere_node.as_table();
                    if (!st) {
                        fail(ctx, "magnetosphere must be an array of tables");
                    }
                    MagnetosphereState state;
                    state.body = body_ref(out, *st, "body", ctx, false);
                    const Body& body = out.bodies[static_cast<size_t>(state.body)];
                    const std::string sctx = ctx + ", magnetosphere of '" + body.name + "'";
                    if (!body.magnetosphere.enabled()) {
                        fail(sctx, "the body has no magnetosphere model");
                    }
                    state.wind = parse_solar_wind(*st, body.magnetosphere, body.magnetosphere.typical, sctx);
                    state.recorded = (*st)["recorded"].value<bool>().value_or(false);
                    if (state.recorded && (!body.magnetosphere.record || st->contains("pressure_npa") || st->contains("bz_nt") ||
                                           st->contains("wind_speed_km_s"))) {
                        fail(sctx, "recorded is for a body with a solar_wind record, instead of a wind of the event's own");
                    }
                    state.faint = (*st)["faint"].value<bool>().value_or(false);
                    state.tail_radii = get_double_or(*st, "tail_radii", 0.0);
                    if (state.tail_radii < 0.0) {
                        fail(sctx, "tail_radii must not be negative");
                    }
                    e.magnetosphere.push_back(state);
                }
            }
            if (const toml::node* snapshots = t->get("orbit_snapshots")) {
                parse_orbit_snapshots(snapshots->as_table(), ctx, e.orbit_snapshots, out);
            }
            e.focus_orbits_only = (*t)["focus_orbits_only"].value<bool>().value_or(false);
            e.light_curve_span_days = get_double_or(*t, "light_curve_span_days", 0.0);
            e.hide_orbits = (*t)["hide_orbits"].value<bool>().value_or(false);
            if (const toml::node* names = t->get("belts")) {
                const toml::array* list = names->as_array();
                if (!list) {
                    fail(ctx, "belts must be an array of belt names");
                }
                e.belts_set = true;
                for (const auto& n : *list) {
                    const std::string name = n.value_or(std::string());
                    const auto it = std::find_if(out.belts.begin(), out.belts.end(),
                                                 [&](const SceneBelt& b) { return b.name == name; });
                    if (it == out.belts.end()) {
                        fail(ctx, "unknown belt '" + name + "'");
                    }
                    e.belts.push_back(static_cast<int>(it - out.belts.begin()));
                }
            }
            if (const auto view = (*t)["magnetic_map"].value<std::string>()) {
                if (*view != "surface" && *view != "deep" && *view != "crust") {
                    fail(ctx, "magnetic_map must be \"surface\", \"deep\" or \"crust\"");
                }
                e.magnetic_map = *view == "deep"    ? FieldMapView::Deep
                                 : *view == "crust" ? FieldMapView::Crust
                                                    : FieldMapView::Surface;
            }
            e.caption = get_string_or(*t, "caption", "");
            if (const toml::node* trails = t->get("trails")) {
                const toml::array* list = trails->as_array();
                if (!list) {
                    fail(ctx, "trails must be an array of tables");
                }
                for (const auto& trail_node : *list) {
                    const toml::table* tt = trail_node.as_table();
                    if (!tt) {
                        fail(ctx, "trails must be an array of tables");
                    }
                    SceneEvent::Trail trail;
                    trail.body = body_ref(out, *tt, "body", ctx, false);
                    const Body& body = out.bodies[static_cast<size_t>(trail.body)];
                    const std::string trail_ctx = ctx + ", trail of '" + body.name + "'";
                    if (!tt->contains("trail") && !tt->contains("trail_history_days")) {
                        fail(trail_ctx, "set trail and/or trail_history_days");
                    }
                    trail.mode = tt->contains("trail") ? parse_trail_mode(get_string(*tt, "trail", trail_ctx), trail_ctx)
                                                       : body.trail;
                    trail.history_days = get_double_or(*tt, "trail_history_days", body.trail_history_days);
                    if (trail.history_days < 0.0) {
                        fail(trail_ctx, "trail_history_days must not be negative");
                    }
                    if (body.mark_periapsides && trail.history_days <= 0.0) {
                        fail(trail_ctx, "mark_periapsides needs trail_history_days");
                    }
                    for (const SceneEvent::Trail& other : e.trails) {
                        if (other.body == trail.body) {
                            fail(trail_ctx, "set twice");
                        }
                    }
                    e.trails.push_back(trail);
                }
            }
            // Bodies drawn only while this event is active (e.g. a planet claim since refuted).
            if (const toml::node* show = t->get("show")) {
                const toml::array* list = show->as_array();
                if (!list) {
                    fail(ctx, "show must be an array of body names");
                }
                for (const auto& name_node : *list) {
                    const std::optional<std::string> name = name_node.value<std::string>();
                    const int k = name ? out.find(*name) : -1;
                    if (k < 0) {
                        fail(ctx, "show: unknown body '" + name.value_or("") + "'");
                    }
                    Body& body = out.bodies[static_cast<size_t>(k)];
                    if (body.event >= 0) {
                        body.also_shown_by.push_back(static_cast<int>(out.events.size()));
                    } else {
                        body.event = static_cast<int>(out.events.size());
                    }
                }
            }
            if (const toml::node* ghost = t->get("ghost")) {
                parse_event_ghost(ghost->as_table(), ctx, static_cast<int>(out.events.size()), e, out);
            }
            out.events.push_back(std::move(e));
        }
    }

    if (const toml::table* sky = root["sky"].as_table()) {
        out.sky.milky_way = get_string_or(*sky, "milky_way", out.sky.milky_way);
        out.sky.milky_way_brightness = get_double_or(*sky, "milky_way_brightness", out.sky.milky_way_brightness);
        if (out.sky.milky_way_brightness < 0.0) {
            fail("sky", "milky_way_brightness must not be negative");
        }
        double v[3] = {0.0, 0.0, 0.0};
        if (sky->contains("viewer_ra_dec_distance_pc")) {
            get_array(*sky, "viewer_ra_dec_distance_pc", "sky", v, 3, 3);
            out.sky.viewer_pc = unit_from_ra_dec(v[0] * kDegToRad, v[1] * kDegToRad) * v[2];
        }
        if (sky->contains("stars")) {
            // A sky made for this viewer by tools/sky/make_galaxy_sky.py.
            SkyStarFile file;
            std::string error;
            if (!load_sky_stars(m_asset_root / get_string(*sky, "stars", "sky"), file, &error)) {
                fail("sky", error);
            }
            for (int i = 0; i < 3; ++i) {
                if (std::abs(file.viewer[i] - v[i]) > 1e-9 * std::max(1.0, std::abs(v[i]))) {
                    fail("sky", "the stars file was made for another viewer_ra_dec_distance_pc; regenerate it");
                }
            }
            out.sky.stars = std::move(file.stars);
            for (CatalogStar& s : out.sky.stars) {
                s.vmag += file.display_mag_offset; // shown as the adapted eye sees them
            }
            out.sky.display_mag_offset = file.display_mag_offset;
            if (!sky->contains("milky_way_brightness")) {
                out.sky.milky_way_brightness = file.milky_way_brightness;
            }
        } else if (sky->contains("viewer_ra_dec_distance_pc")) {
            StarCatalog catalog;
            std::string error;
            if (!load_star_catalog(m_asset_root / "stars" / "hyg.csv", catalog, &error)) {
                fail("sky", error);
            }
            if (v[2] > catalog.max_viewer_pc) {
                fail("sky", "the star catalog is only complete for viewers within " +
                                std::to_string(catalog.max_viewer_pc) + " pc of the Sun");
            }
            // Catalog stars that are the scene's own (hide_hip: Hipparcos numbers).
            std::vector<int> hidden;
            if (const toml::array* hide = (*sky)["hide_hip"].as_array()) {
                for (const toml::node& n : *hide) {
                    const std::optional<int64_t> hip = n.value<int64_t>();
                    if (!hip || *hip <= 0) {
                        fail("sky", "hide_hip must list Hipparcos numbers");
                    }
                    hidden.push_back(static_cast<int>(*hip));
                }
            }
            out.sky.stars = catalog_sky(catalog, out.sky.viewer_pc, hidden,
                                        get_double_or(*sky, "own_system_pc", kOwnSystemPc));
        }
        if (const toml::table* c = (*sky)["cluster"].as_table()) {
            const std::string ctx = "sky.cluster";
            ClusterView view;
            double pair[2];
            get_array(*c, "center_ra_dec_deg", ctx, pair, 2, 2);
            view.center_ra_deg = pair[0];
            view.center_dec_deg = pair[1];
            get_array(*c, "viewer_ra_dec_deg", ctx, pair, 2, 2);
            view.viewer_ra_deg = pair[0];
            view.viewer_dec_deg = pair[1];
            view.distance_pc = get_double(*c, "distance_pc", ctx);
            view.viewer_depth_pc = get_double_or(*c, "viewer_depth_pc", 0.0);
            std::string error;
            if (!load_cluster_stars(m_asset_root / get_string(*c, "file", ctx), view, out.sky.stars, &error)) {
                fail(ctx, error);
            }
        }
    }

    for (const SceneEvent& event : out.events) {
        out.view.max_distance_km = std::max(out.view.max_distance_km, 3.0 * event.distance_km);
    }
    for (const SceneEvent& event : out.events) {
        if (event.from_earth && !(glm::length(out.sky.viewer_pc) > 0.0)) {
            fail("event '" + event.name + "'", "from_earth needs sky.viewer_ra_dec_distance_pc away from Earth");
        }
    }

    if (const toml::table* view = root["view"].as_table()) {
        const std::string ctx = "view";
        if (view->contains("focus")) {
            out.view.focus = body_ref(out, *view, "focus", ctx, false);
        }
        if (view->contains("event")) {
            const std::string name = get_string(*view, "event", ctx);
            for (size_t i = 0; i < out.events.size(); ++i) {
                if (out.events[i].name == name) out.view.initial_event = static_cast<int>(i);
            }
            if (out.view.initial_event < 0) fail(ctx, "unknown initial event '" + name + "'");
        }
        out.view.distance_km = get_double_or(*view, "distance_km", 0.0);
        out.view.max_distance_km = std::max(out.view.max_distance_km, 3.0 * out.view.distance_km);
        out.view.pitch_rad = get_double_or(*view, "pitch_deg", out.view.pitch_rad * kRadToDeg) * kDegToRad;
        out.view.yaw_rad = get_double_or(*view, "yaw_deg", out.view.yaw_rad * kRadToDeg) * kDegToRad;
        if (view->contains("frame")) {
            out.view.frame = frame_ref(*view, ctx);
        }
        const std::string start = get_string_or(*view, "start", "now");
        out.view.start_now = start == "now";
        if (!out.view.start_now) {
            out.view.start_tdb = parse_time(*view, "start", ctx, out.calendar);
        }
        out.view.warp = get_double_or(*view, "warp", out.view.warp);
        const std::string surfaces = get_string_or(*view, "star_surfaces", "equal");
        if (surfaces != "equal" && surfaces != "relative") {
            fail(ctx, "star_surfaces must be \"equal\" or \"relative\"");
        }
        out.view.relative_star_surfaces = surfaces == "relative";
        if (const std::string up = get_string_or(*view, "up", ""); !up.empty()) {
            out.view.up_icrf = parse_up(out, up, ctx, out.view.start_now ? 0.0 : out.view.start_tdb);
        }
    }

    // [observed_light_curve]: a recorded light curve (see ObservedLightCurve):
    // '#' comments, a header line, then "year,magnitude,..." rows (Julian
    // years, ascending; further columns ignored).
    if (const toml::table* olc = root["observed_light_curve"].as_table()) {
        const std::string ctx = "observed_light_curve";
        ObservedLightCurve& curve = out.observed_light_curve;
        const std::string file = get_string(*olc, "file", ctx);
        std::ifstream in(m_asset_root / file);
        if (!in) {
            fail(ctx, "cannot open " + file);
        }
        std::string line;
        bool header_seen = false;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') {
                continue;
            }
            if (!header_seen) {
                header_seen = true;
                continue;
            }
            double year = 0.0;
            double magnitude = 0.0;
            if (std::sscanf(line.c_str(), "%lf,%lf", &year, &magnitude) != 2) {
                fail(ctx, file + ": bad line '" + line + "'");
            }
            const double t = tdb_from_julian_year(year);
            if (!curve.t_tdb.empty() && t <= curve.t_tdb.back()) {
                fail(ctx, file + ": years must ascend");
            }
            curve.t_tdb.push_back(t);
            curve.magnitude.push_back(static_cast<float>(magnitude));
        }
        if (curve.t_tdb.size() < 2) {
            fail(ctx, file + ": needs at least two points");
        }
        curve.band = get_string_or(*olc, "band", curve.band);
        curve.source = get_string_or(*olc, "source", "");
        curve.from_tdb = olc->contains("from") ? parse_time(*olc, "from", ctx) : curve.t_tdb.front();
        curve.to_tdb = olc->contains("to") ? parse_time(*olc, "to", ctx) : curve.t_tdb.back();
        curve.gap_s = get_double_or(*olc, "gap_years", 3.0) * kDaysPerJulianYear * kSecondsPerDay;
        if (curve.to_tdb <= curve.from_tdb || curve.gap_s <= 0.0) {
            fail(ctx, "needs from before to and a positive gap_years");
        }
        // Optional: stars shown as bright as observed, relative to the reference time.
        if (const toml::node* stars = olc->get("stars")) {
            const toml::array* list = stars->as_array();
            if (!list || list->empty()) {
                fail(ctx, "stars must be an array of star names");
            }
            for (const auto& name : *list) {
                const auto s = name.value<std::string>();
                const int i = s ? out.find(*s) : -1;
                if (i < 0 || out.bodies[static_cast<size_t>(i)].kind != BodyKind::Star) {
                    fail(ctx, "stars must name star bodies");
                }
                curve.stars.push_back(i);
            }
        }
        if (olc->contains("jet_knot") || olc->contains("jet_body")) {
            curve.jet_body = body_ref(out, *olc, "jet_body", ctx, false);
            const auto& jet = out.bodies[static_cast<size_t>(curve.jet_body)].jet;
            const std::string name = get_string(*olc, "jet_knot", ctx);
            if (jet) {
                for (size_t i = 0; i < jet->knots.size(); ++i) {
                    if (jet->knots[i].name == name) {
                        curve.jet_knot = static_cast<int>(i);
                        break;
                    }
                }
            }
            if (curve.jet_knot < 0) {
                fail(ctx, "unknown jet knot '" + name + "'");
            }
        }
        if (!curve.stars.empty() || curve.jet_body >= 0) {
            curve.reference_magnitude = observed_magnitude_held(curve, parse_time(*olc, "reference_time", ctx));
        }
    }

    // [light_curve]: the stars' light as seen from `observer` (see LightCurve).
    if (const toml::table* lc = root["light_curve"].as_table()) {
        const std::string ctx = "light_curve";
        LightCurve& curve = out.light_curve;
        curve.observer = body_ref(out, *lc, "observer", ctx, false);
        curve.band = get_string_or(*lc, "band", curve.band);
        curve.wavelength_nm = get_double_or(*lc, "wavelength_nm", curve.wavelength_nm);
        curve.limb_darkening = get_double_or(*lc, "limb_darkening", curve.limb_darkening);
        curve.span_days = get_double(*lc, "span_days", ctx);
        curve.default_span_days = curve.span_days;
        if (curve.wavelength_nm <= 0.0 || curve.span_days <= 0.0 || curve.limb_darkening < 0.0 ||
            curve.limb_darkening > 1.0) {
            fail(ctx, "needs wavelength_nm > 0, span_days > 0 and 0 <= limb_darkening <= 1");
        }
        curve.shown_during_flare = (*lc)["shown_during_flare"].value<bool>().value_or(false);
        if (lc->contains("shown_under")) {
            curve.shown_under = body_ref(out, *lc, "shown_under", ctx, false);
        }
        if (const toml::array* listed = (*lc)["stars"].as_array()) {
            for (const toml::node& n : *listed) {
                const std::optional<std::string> name = n.value<std::string>();
                const int k = name ? out.find(*name) : -1;
                if (k < 0 || out.bodies[static_cast<size_t>(k)].kind != BodyKind::Star) {
                    fail(ctx, "stars: not a star: '" + name.value_or("") + "'");
                }
                curve.stars.push_back(k);
            }
        } else {
            for (size_t i = 0; i < out.bodies.size(); ++i) {
                const Body& b = out.bodies[i];
                if (b.kind == BodyKind::Star && static_cast<int>(i) != curve.observer) {
                    curve.stars.push_back(static_cast<int>(i));
                }
            }
        }
        if (curve.stars.empty() || curve.stars.size() > 9) {
            fail(ctx, "needs 1 to 9 stars besides the observer");
        }
        for (int index : curve.stars) {
            const Body& star = out.bodies[static_cast<size_t>(index)];
            if (!star.accretion_disk) {
                continue;
            }
            if (curve.stars.size() != 2 || curve.observer == index || curve.observer == star.synchronous_with ||
                std::find(curve.stars.begin(), curve.stars.end(), star.synchronous_with) == curve.stars.end()) {
                fail(ctx, "a disk light curve needs the gainer, its Roche-lobe donor and a separate observer");
            }
            curve.disk_gainer = index;
        }
        set_light_curve_reference(out);
    }

    // [pinwheel]: a colliding-wind binary's dust spiral (see Pinwheel).
    if (const toml::table* pw = root["pinwheel"].as_table()) {
        const std::string ctx = "pinwheel";
        Pinwheel& p = out.pinwheel;
        p.center = body_ref(out, *pw, "center", ctx, false);
        p.primary = body_ref(out, *pw, "primary", ctx, false);
        p.secondary = body_ref(out, *pw, "secondary", ctx, false);
        p.period_s = get_double(*pw, "period_days", ctx) * kSecondsPerDay;
        p.speed_km_s = get_double(*pw, "speed_km_s", ctx);
        p.opening_angle_deg = get_double(*pw, "opening_angle_deg", ctx);
        p.nucleation_radius_km = get_double(*pw, "nucleation_radius_au", ctx) * kAuKm;
        p.wall_sigma_km = get_double(*pw, "wall_sigma_au", ctx) * kAuKm;
        // Gas glowing in a line, or dust: its temperatures and albedo.
        p.emission = pw->contains("emission_color");
        if (p.emission) {
            p.emission_color = parse_color(*pw, "emission_color", ctx, glm::vec3(1.0f));
        } else {
            p.nucleation_temperature_k = get_double(*pw, "nucleation_temperature_k", ctx);
            p.temperature_index = get_double(*pw, "temperature_index", ctx);
            p.visible_albedo = get_double(*pw, "visible_albedo", ctx);
        }
        const double turns = get_double(*pw, "turns", ctx);
        const double rings = get_double(*pw, "rings_per_turn", ctx);
        const double grains = get_double(*pw, "grains_per_ring", ctx);
        if (p.period_s <= 0.0 || p.speed_km_s <= 0.0 || p.nucleation_radius_km <= 0.0 ||
            p.nucleation_temperature_k <= 0.0 || p.wall_sigma_km <= 0.0 || p.opening_angle_deg <= 0.0 ||
            p.opening_angle_deg >= 180.0 || p.visible_albedo < 0.0 || p.visible_albedo > 1.0) {
            fail(ctx, "needs positive period, speed, nucleation radius and temperature, wall_sigma_au, "
                      "0 < opening angle < 180 and 0 <= visible_albedo <= 1");
        }
        if (turns < 1.0 || rings < 1.0 || grains < 1.0 || turns != std::floor(turns) || rings != std::floor(rings) ||
            grains != std::floor(grains) || turns * rings * grains > 4.0e6) {
            fail(ctx, "turns, rings_per_turn and grains_per_ring must be whole, positive, at most 4 million grains");
        }
        p.turns = static_cast<int>(turns);
        // Optional: acceleration by radiation pressure, a window of dust
        // production in true anomaly and how the rate varies within it.
        p.acceleration_km_s2 = get_double_or(*pw, "acceleration_km_s_per_year", 0.0) /
                               (kDaysPerJulianYear * kSecondsPerDay);
        p.acceleration_end_km = get_double_or(*pw, "acceleration_end_au", 0.0) * kAuKm;
        if (p.acceleration_km_s2 < 0.0 || (p.acceleration_km_s2 > 0.0 && p.acceleration_end_km < p.nucleation_radius_km)) {
            fail(ctx, "acceleration_km_s_per_year must not be negative, and needs acceleration_end_au beyond the "
                      "nucleation radius");
        }
        if (pw->contains("dust_true_anomaly_deg")) {
            double window[2];
            get_array(*pw, "dust_true_anomaly_deg", ctx, window, 2, 2);
            p.windowed = true;
            p.window_on_deg = window[0];
            p.window_off_deg = window[1];
            if (window[0] < -180.0 || window[1] > 180.0 || window[0] >= window[1]) {
                fail(ctx, "dust_true_anomaly_deg must be [on, off] with -180 <= on < off <= 180");
            }
            const Body& a = out.bodies[static_cast<size_t>(p.primary)];
            const Body& b = out.bodies[static_cast<size_t>(p.secondary)];
            if (a.body_gm_km3_s2 <= 0.0 || b.body_gm_km3_s2 <= 0.0) {
                fail(ctx, "dust_true_anomaly_deg needs the masses (body_gm_km3_s2) of primary and secondary");
            }
        }
        p.display_reference_km = get_double_or(*pw, "display_reference_au", 0.0) * kAuKm;
        p.display_gamma = get_double_or(*pw, "display_gamma", p.display_gamma);
        if (p.display_reference_km < 0.0 || p.display_gamma <= 0.0 || p.display_gamma > 1.0) {
            fail(ctx, "display_reference_au must not be negative, and 0 < display_gamma <= 1");
        }
        const std::string ring_weights = get_string_or(*pw, "ring_weights", "time");
        if (ring_weights != "time" && ring_weights != "angle") {
            fail(ctx, "ring_weights must be \"time\" or \"angle\"");
        }
        p.weight_by_angle = ring_weights == "angle";
        if (p.weight_by_angle && !p.windowed) {
            fail(ctx, "ring_weights = \"angle\" needs dust_true_anomaly_deg");
        }
        if (pw->contains("from")) {
            p.t_from_tdb = parse_time(*pw, "from", ctx);
        }
        p.modulation_sigma_deg = get_double_or(*pw, "modulation_sigma_deg", 0.0);
        p.trailing_sigma_deg = get_double_or(*pw, "trailing_sigma_deg", 0.0);
        if (p.modulation_sigma_deg < 0.0 || p.trailing_sigma_deg < 0.0 || (p.modulation_sigma_deg > 0.0 && !p.windowed)) {
            fail(ctx, "modulation_sigma_deg needs dust_true_anomaly_deg; sigmas must not be negative");
        }
        // The grains repeat every period: the pair's orbit must too.
        auto axis = [&](double t) {
            return glm::normalize(out.icrf_state_at(p.secondary, t).position -
                                  out.icrf_state_at(p.primary, t).position);
        };
        if (glm::length(axis(p.t_ref_tdb + p.period_s) - axis(p.t_ref_tdb)) > 1e-6) {
            fail(ctx, "period_days must be the period of the secondary's orbit around the primary");
        }
        if (p.windowed) {
            // Rings are placed by true anomaly from the two-body orbit of these masses.
            const double gm = out.bodies[static_cast<size_t>(p.primary)].body_gm_km3_s2 +
                              out.bodies[static_cast<size_t>(p.secondary)].body_gm_km3_s2;
            const State sa = out.icrf_state_at(p.primary, p.t_ref_tdb);
            const State sb = out.icrf_state_at(p.secondary, p.t_ref_tdb);
            const glm::dvec3 r = sb.position - sa.position;
            const glm::dvec3 v = sb.velocity - sa.velocity;
            const double a_km = 1.0 / (2.0 / glm::length(r) - glm::dot(v, v) / gm);
            const double period = kTwoPi * std::sqrt(a_km * a_km * a_km / gm);
            if (!(a_km > 0.0) || std::abs(period / p.period_s - 1.0) > 1e-6) {
                fail(ctx, "the masses of primary and secondary must give the orbit's period");
            }
        }
        build_pinwheel_grains(out, p, static_cast<int>(rings), static_cast<int>(grains));
    }

    // [[nebulae]]: expanding shells lit by their star (see Nebula), each from a
    // 3D model in its own units: where the star is in the model, how large a
    // unit was at the reference time, and how the model sits on the sky.
    if (const toml::node* node = root.get("nebulae")) {
        const toml::array* list = node->as_array();
        if (!list) {
            fail("nebulae", "must be an array of tables ([[nebulae]])");
        }
        for (const auto& entry : *list) {
            const toml::table* nb = entry.as_table();
            if (!nb) {
                fail("nebulae", "entries must be tables");
            }
            Nebula n;
            n.name = get_string(*nb, "name", "nebulae");
            const std::string ctx = "nebula '" + n.name + "'";
            n.center = body_ref(out, *nb, "center", ctx, false);
            n.t_ejection_tdb = parse_time(*nb, "ejection_time", ctx);
            n.t_reference_tdb = parse_time(*nb, "reference_time", ctx);
            n.infrared_only = (*nb)["infrared_only"].value<bool>().value_or(false);
            // Either a 3D model, or the dust of one collision ([nebulae.stream]).
            const toml::table* stream = (*nb)["stream"].as_table();
            const std::string light = get_string_or(*nb, "light", "scattered");
            if (light != "scattered" && light != "emission") {
                fail(ctx, "light must be \"scattered\" or \"emission\"");
            }
            n.light = light == "emission" ? NebulaLight::Emission : NebulaLight::Scattered;
            n.wall_sigma_km = get_double(*nb, "wall_sigma_au", ctx) * kAuKm;
            n.asymmetry_g = n.light == NebulaLight::Scattered ? get_double(*nb, "asymmetry_g", ctx) : 0.0;
            n.color = parse_color(*nb, "color", ctx, glm::vec3(1.0f));
            n.display_reference_km = get_double(*nb, "display_reference_au", ctx) * kAuKm;
            n.display_gamma = get_double_or(*nb, "display_gamma", n.display_gamma);
            n.visible_display_gain = get_double_or(*nb, "visible_display_gain", n.visible_display_gain);
            const double grains = get_double(*nb, "grains", ctx);
            if (n.t_reference_tdb <= n.t_ejection_tdb || n.wall_sigma_km <= 0.0 || std::abs(n.asymmetry_g) >= 1.0 ||
                n.display_reference_km <= 0.0 || n.display_gamma <= 0.0 || n.display_gamma > 1.0 ||
                !(n.visible_display_gain > 0.0 && n.visible_display_gain <= 100.0)) {
                fail(ctx, "needs reference_time after ejection_time, positive wall_sigma_au and "
                          "display_reference_au, |asymmetry_g| < 1, 0 < display_gamma <= 1 and "
                          "0 < visible_display_gain <= 100");
            }
            if (grains < 1.0 || grains > 2.0e6 || grains != std::floor(grains)) {
                fail(ctx, "grains must be whole, 1 .. 2 million");
            }
            // Optional: its dust in the thermal infrared, layer by layer.
            n.temperature_index = get_double_or(*nb, "temperature_index", n.temperature_index);
            if (const toml::node* layers = nb->get("infrared")) {
                const toml::array* arr = layers->as_array();
                if (!arr || arr->empty() || arr->size() > 4) {
                    fail(ctx, "infrared must be 1 to 4 tables ([[nebulae.infrared]])");
                }
                for (const auto& layer_node : *arr) {
                    const toml::table* lt = layer_node.as_table();
                    if (!lt) {
                        fail(ctx, "infrared entries must be tables");
                    }
                    NebulaLayer layer;
                    layer.radius_share = get_double(*lt, "radius_share", ctx);
                    layer.wall_sigma_km = get_double(*lt, "wall_sigma_au", ctx) * kAuKm;
                    layer.column = get_double(*lt, "column", ctx);
                    layer.temperature_k = get_double(*lt, "temperature_k", ctx);
                    if (layer.radius_share <= 0.0 || layer.wall_sigma_km <= 0.0 || layer.column <= 0.0 ||
                        layer.temperature_k <= 0.0) {
                        fail(ctx, "infrared layers need positive radius_share, wall_sigma_au, column and "
                                  "temperature_k");
                    }
                    n.infrared.push_back(layer);
                }
                if (n.temperature_index < 0.0 || n.temperature_index > 1.0) {
                    fail(ctx, "temperature_index must be 0 .. 1");
                }
            }
            if (n.infrared_only && n.infrared.empty()) {
                fail(ctx, "infrared_only needs infrared layers");
            }
            if (stream) {
                const std::string stream_ctx = ctx + " stream";
                DustStream s;
                s.gm_km3_s2 = get_double(*stream, "gm_km3_s2", stream_ctx);
                s.radius_km = get_double(*stream, "radius_au", stream_ctx) * kAuKm;
                s.argument_deg = get_double(*stream, "argument_deg", stream_ctx);
                VisualOrbit plane;
                plane.i_deg = get_double(*stream, "i_deg", stream_ctx);
                plane.node_deg = get_double(*stream, "node_deg", stream_ctx);
                double sky[2];
                get_array(*stream, "sky_ra_dec_deg", stream_ctx, sky, 2, 2);
                plane.ra_deg = sky[0];
                plane.dec_deg = sky[1];
                s.orbit_to_icrf = visual_orbit_frame(plane);
                s.beta_lo = get_double(*stream, "beta_lo", stream_ctx);
                s.beta_hi = get_double(*stream, "beta_hi", stream_ctx);
                s.age_s = n.t_reference_tdb - n.t_ejection_tdb;
                s.kick_share = get_double_or(*stream, "kick_share", 0.0);
                s.weight_index = get_double_or(*stream, "weight_index", 0.0);
                if (stream->contains("ism_h_per_cm3")) {
                    // The wind's velocity: along a position angle and 90 deg on from it.
                    double wind[2];
                    get_array(*stream, "ism_velocity_au_yr", stream_ctx, wind, 2, 2);
                    const double pa = get_double(*stream, "ism_pa_deg", stream_ctx) * kDegToRad;
                    // A plane's first axis lies on the sky at position angle node_deg.
                    const double node_rad = plane.node_deg * kDegToRad;
                    const glm::dvec3 toward_node = visual_orbit_frame(plane)[0];
                    VisualOrbit turned = plane;
                    turned.node_deg += 90.0;
                    const glm::dvec3 ahead_on_sky = visual_orbit_frame(turned)[0];
                    const auto on_sky = [&](double angle) {
                        return std::cos(angle - node_rad) * toward_node + std::sin(angle - node_rad) * ahead_on_sky;
                    };
                    constexpr double kAuYrToKmS = kAuKm / (365.25 * 86400.0);
                    s.ism_velocity_km_s = kAuYrToKmS * (wind[0] * on_sky(pa) + wind[1] * on_sky(pa + 0.5 * kPi));
                    const double h = get_double(*stream, "ism_h_per_cm3", stream_ctx);
                    const double luminosity = get_double(*stream, "luminosity_solar", stream_ctx);
                    const double q = get_double(*stream, "radiation_q", stream_ctx);
                    if (h <= 0.0 || luminosity <= 0.0 || q <= 0.0) {
                        fail(stream_ctx, "needs positive ism_h_per_cm3, luminosity_solar and radiation_q");
                    }
                    s.ism_drag_per_km = dust_stream_drag_per_km(s.gm_km3_s2, luminosity, q, h);
                    s.ism_beta_index = get_double_or(*stream, "ism_beta_index", s.ism_beta_index);
                }
                const double patch_km = get_double(*stream, "patch_sigma_au", stream_ctx) * kAuKm;
                if (s.gm_km3_s2 <= 0.0 || s.radius_km <= 0.0 || s.beta_hi <= s.beta_lo || s.kick_share < 0.0 ||
                    patch_km <= 0.0) {
                    fail(stream_ctx, "needs positive gm_km3_s2, radius_au and patch_sigma_au, beta_hi > beta_lo and "
                                     "kick_share >= 0");
                }
                build_dust_stream(s, static_cast<int>(grains), patch_km, n);
            } else {
                const double unit_km = get_double(*nb, "unit_au", ctx) * kAuKm;
                const double polar_scale = get_double_or(*nb, "polar_scale", 1.0);
                if (unit_km <= 0.0 || polar_scale <= 0.0) {
                    fail(ctx, "needs positive unit_au and polar_scale");
                }
                double center[3];
                get_array(*nb, "model_center", ctx, center, 3, 3);
                double sky[2];
                get_array(*nb, "sky_ra_dec_deg", ctx, sky, 2, 2);
                const glm::dmat3 to_icrf =
                    nebula_model_to_icrf(sky[0], sky[1], get_double(*nb, "axis_pa_deg", ctx),
                                         get_double(*nb, "axis_tilt_deg", ctx), get_double(*nb, "roll_deg", ctx));
                ShapeModel shape;
                std::string error;
                if (!load_shape_model(m_asset_root / get_string(*nb, "shape", ctx), shape, &error)) {
                    fail(ctx, error);
                }
                build_nebula_grains(shape, glm::dvec3(center[0], center[1], center[2]), unit_km, polar_scale, to_icrf,
                                    static_cast<int>(grains), n);
            }
            out.nebulae.push_back(std::move(n));
        }
        if (out.nebulae.size() > 4) {
            fail("nebulae", "at most 4");
        }
    }

    // [disk]: dust seen through, in a few components (see Disk).
    if (const toml::table* table = root["disk"].as_table()) {
        parse_disk(*table, out);
    }
    for (const SceneEvent& e : out.events) {
        if (e.disk_r2_scaled && (!out.disk.enabled() || out.disk.thick)) {
            fail("event '" + e.name + "'", "disk_r2_scaled needs a [disk] that is not thick");
        }
    }
    // Zeeman-Doppler dipoles: tilted from the visible rotation pole toward the longitude that
    // faces us at the published phase. That holds whichever way the star actually turns.
    for (const ZdiDipole& z : m_zdi_dipoles) {
        Body& body = out.bodies[static_cast<size_t>(z.body)];
        const std::string dctx = "body '" + body.name + "' magnetic_field dipole";
        const int sun = out.find("Sun");
        if (sun < 0) {
            fail(dctx, "needs the Sun's body, for the direction to the observer");
        }
        const double t_face = (z.phase_zero_jd + z.phase * z.period_days - kJ2000Jd) * kSecondsPerDay;
        if (body.synchronous_with >= 0) {
            const glm::dvec3 x0 = out.body_to_icrf(body, t_face)[0];
            const glm::dvec3 x1 = out.body_to_icrf(body, t_face + z.period_days * kSecondsPerDay)[0];
            if (glm::dot(x0, x1) < std::cos(0.1 * kDegToRad)) {
                fail(dctx, "a synchronous star's orbit must take period_days");
            }
        }
        const glm::dvec3 to_observer =
            glm::normalize(out.icrf_state_at(sun, t_face).position - out.icrf_state_at(z.body, t_face).position);
        const glm::dvec3 seen = glm::transpose(out.body_to_icrf(body, t_face)) * to_observer; // body frame
        const double up = seen.z >= 0.0 ? 1.0 : -1.0; // the visible rotation pole
        const glm::dvec3 toward = glm::normalize(glm::dvec3(seen.x, seen.y, 0.0));
        const double tilt = z.tilt_deg * kDegToRad;
        const glm::dvec3 visible_pole = std::cos(tilt) * glm::dvec3(0.0, 0.0, up) + std::sin(tilt) * toward;
        // Where the field leaves; Br there is 2 g for a dipole, so g is half the polar strength.
        const glm::dvec3 outward = z.visible_pole_positive ? visible_pole : -visible_pole;
        const double g = 0.5 * z.polar_g * 1e5; // nT
        auto model = std::make_shared<MagneticField>();
        model->set_coefficient(false, 1, 0, g * outward.z);
        model->set_coefficient(false, 1, 1, g * outward.x);
        model->set_coefficient(true, 1, 1, g * outward.y);
        BodyMagneticField& m = body.magnetic_field;
        m.model = model;
        m.lines = trace_field_lines(*model, m.line_settings);
    }

    // Coronal loops toward the companion: the star turns with its orbit, its x toward the companion.
    for (const CompanionLoop& c : m_companion_loops) {
        Body& body = out.bodies[static_cast<size_t>(c.body)];
        const std::string lctx = "body '" + body.name + "' magnetic_field companion_loop";
        if (body.synchronous_with < 0) {
            fail(lctx, "needs a star that turns with its orbit (synchronous, or filling its Roche lobe)");
        }
        BodyMagneticField& m = body.magnetic_field;
        if (!(m.line_settings.max_radius > c.l_max)) {
            fail(lctx, "max_radius must be beyond the outer shell");
        }
        // Aligned with the orbit's normal; which way it points is not known (Br at the north
        // pole taken as negative, as on Earth).
        auto model = std::make_shared<MagneticField>();
        model->set_coefficient(false, 1, 0, -0.5 * c.polar_g * 1e5);
        FieldLineSettings& settings = m.line_settings;
        settings.l_shells.clear();
        settings.loop_l_min = c.l_min;
        settings.loop_l_max = c.l_max;
        // A Roche lobe's sides and poles, as the spheroid the lines end on.
        if (body.roche) {
            settings.surface_equatorial = body.roche->side_km / m.reference_radius_km;
            settings.surface_polar = body.roche->pole_km / m.reference_radius_km;
        } else {
            settings.surface_equatorial = body.equatorial_radius_km / m.reference_radius_km;
            settings.surface_polar = body.polar_radius_km / m.reference_radius_km;
        }
        m.model = model;
        m.lines = trace_field_lines(*model, settings);
    }

    out.set_active_frame(out.view.frame);
}

void Loader::parse_disk(const toml::table& t, Scene& out) const
{
    const std::string ctx = "disk";
    Disk& disk = out.disk;
    disk.center = body_ref(out, t, "center", ctx, false);
    disk.inner_au = get_double(t, "inner_au", ctx);
    disk.outer_au = get_double(t, "outer_au", ctx);
    disk.extent_au = get_double(t, "extent_au", ctx);
    disk.display_reference_au = get_double(t, "display_reference_au", ctx);
    disk.display_gamma = get_double_or(t, "display_gamma", disk.display_gamma);
    disk.display_adapt_au = get_double_or(t, "display_adapt_au", disk.display_adapt_au);
    disk.thick = t["thick"].value<bool>().value_or(false);
    disk.albedo = get_double_or(t, "albedo", 0.0);
    disk.asymmetry = get_double_or(t, "asymmetry", 0.0);
    if (disk.albedo < 0.0 || disk.albedo >= 1.0 || std::abs(disk.asymmetry) >= 1.0 || (disk.albedo > 0.0 && !disk.thick)) {
        fail(ctx, "albedo must be in 0..1 and asymmetry in -1..1, and an albedo needs a thick disk");
    }
    disk.gas_velocity_km_s = get_double_or(t, "gas_velocity_km_s", disk.gas_velocity_km_s);
    disk.gas_display_gain = get_double_or(t, "gas_display_gain", disk.gas_display_gain);
    if (disk.gas_velocity_km_s <= 0.0 || disk.gas_display_gain <= 0.0) {
        fail(ctx, "gas_velocity_km_s and gas_display_gain must be positive");
    }
    if (!(disk.inner_au > 0.0) || disk.outer_au <= disk.inner_au || disk.extent_au <= 0.0 ||
        disk.display_reference_au <= disk.inner_au || disk.display_reference_au >= disk.outer_au ||
        disk.display_gamma <= 0.0 || disk.display_gamma > 1.0 || disk.display_adapt_au <= 0.0) {
        fail(ctx, "needs 0 < inner_au < display_reference_au < outer_au, positive extent_au and "
                  "display_adapt_au, and 0 < display_gamma <= 1");
    }
    get_array(t, "phase_g", ctx, disk.phase_g.data(), 3, 3);
    get_array(t, "phase_w", ctx, disk.phase_w.data(), 3, 3);
    double sky[2];
    get_array(t, "sky_ra_dec_deg", ctx, sky, 2, 2);

    const toml::array* list = t["components"].as_array();
    if (!list || list->empty() || list->size() > kDiskMaxComponents) {
        fail(ctx, "needs 1 to " + std::to_string(kDiskMaxComponents) + " components ([[disk.components]])");
    }
    for (const auto& entry : *list) {
        const toml::table* ct = entry.as_table();
        if (!ct) {
            fail(ctx, "components must be tables");
        }
        DiskComponent c;
        c.name = get_string(*ct, "name", ctx);
        const std::string cctx = "disk component '" + c.name + "'";
        // The plane as a visual orbit's: the same node and inclination convention.
        VisualOrbit plane;
        plane.i_deg = get_double(*ct, "i_deg", cctx);
        plane.node_deg = get_double(*ct, "node_deg", cctx);
        plane.ra_deg = sky[0];
        plane.dec_deg = sky[1];
        c.to_icrf = visual_orbit_frame(plane);
        c.sigma_au = get_double(*ct, "sigma_au", cctx);
        c.sigma2_au = get_double_or(*ct, "sigma2_au", c.sigma_au);
        c.share2 = get_double_or(*ct, "share2", 0.0);
        c.flare_radius_au = get_double(*ct, "flare_radius_au", cctx);
        c.flare_index = get_double_or(*ct, "flare_index", c.flare_index);
        if (const toml::node* asymmetry = ct->get("scattered_asymmetry")) {
            const toml::table* halo = asymmetry->as_table();
            if (!halo || disk.thick) {
                fail(cctx, "scattered_asymmetry must be a table in an optically thin disk");
            }
            c.asymmetry_start_au = get_double(*halo, "start_au", cctx);
            c.asymmetry_full_au = get_double(*halo, "full_au", cctx);
            c.warp_over_radius = get_double_or(*halo, "warp_over_radius", 0.0);
            c.contrast = get_double_or(*halo, "contrast", 0.0);
            if (c.asymmetry_start_au < 0.0 || c.asymmetry_full_au <= c.asymmetry_start_au ||
                std::abs(c.warp_over_radius) > 1.0 || std::abs(c.contrast) >= 1.0) {
                fail(cctx, "scattered_asymmetry needs 0 <= start_au < full_au, |warp_over_radius| <= 1 and |contrast| < 1");
            }
        }
        c.tau_per_column = get_double_or(*ct, "tau_per_column", 0.0);
        if (c.flare_index < 0.0 || c.tau_per_column < 0.0 || (c.tau_per_column > 0.0 && !disk.thick)) {
            fail(cctx, "flare_index and tau_per_column must not be negative, and tau_per_column needs a thick disk");
        }
        c.gain[static_cast<size_t>(DiskView::Scattered)] = get_double_or(*ct, "scattered", 0.0);
        c.gain[static_cast<size_t>(DiskView::Infrared)] = get_double_or(*ct, "infrared", 0.0);
        c.gain[static_cast<size_t>(DiskView::Millimeter)] = get_double_or(*ct, "millimeter", 0.0);
        c.gain[static_cast<size_t>(DiskView::Gas)] = get_double_or(*ct, "gas", 0.0);
        const glm::vec3 color = parse_color(*ct, "color", cctx, glm::vec3(1.0f));
        c.color = srgb_to_linear(glm::dvec3(color));
        c.color /= std::max({c.color.x, c.color.y, c.color.z, 1e-6});
        c.temperature_k = get_double(*ct, "temperature_k", cctx);
        c.temperature_radius_au = get_double(*ct, "temperature_radius_au", cctx);
        c.temperature_index = get_double(*ct, "temperature_index", cctx);
        if (c.sigma_au <= 0.0 || c.sigma2_au <= 0.0 || c.share2 < 0.0 || c.share2 > 1.0 || c.flare_radius_au <= 0.0 ||
            c.temperature_k <= 0.0 || c.temperature_radius_au <= 0.0 || c.temperature_index < 0.0 ||
            c.gain[0] < 0.0 || c.gain[1] < 0.0 || c.gain[2] < 0.0 || c.gain[3] < 0.0 ||
            std::max({c.gain[0], c.gain[1], c.gain[2], c.gain[3]}) <= 0.0) {
            fail(cctx, "needs positive sizes and temperature, share2 in 0..1, non-negative view gains and at "
                       "least one of them");
        }
        // The column: a Gaussian ring, or a table interpolated in ln r and ln column.
        if (ct->contains("ring_center_au")) {
            const double center = get_double(*ct, "ring_center_au", cctx);
            const double sigma = get_double(*ct, "ring_sigma_au", cctx);
            const double sigma_out = get_double_or(*ct, "ring_sigma_out_au", sigma); // beyond the peak, if different
            if (sigma <= 0.0 || sigma_out <= 0.0) {
                fail(cctx, "ring_sigma_au and ring_sigma_out_au must be positive");
            }
            // A second ring on top of it, as a share of the first's peak.
            const double center2 = get_double_or(*ct, "ring2_center_au", 0.0);
            const double sigma2 = get_double_or(*ct, "ring2_sigma_au", 1.0);
            const double share = get_double_or(*ct, "ring2_share", 0.0);
            if (share < 0.0 || sigma2 <= 0.0) {
                fail(cctx, "ring2_share must not be negative and ring2_sigma_au must be positive");
            }
            for (int i = 0; i < kDiskRadialCount; ++i) {
                const double radius = disk_radial_au(disk, i);
                const double x = (radius - center) / (radius < center ? sigma : sigma_out);
                const double x2 = (radius - center2) / sigma2;
                c.column[static_cast<size_t>(i)] = std::exp(-0.5 * x * x) + share * std::exp(-0.5 * x2 * x2);
            }
        } else {
            const toml::array* radii = (*ct)["radial_au"].as_array();
            const toml::array* column = (*ct)["column"].as_array();
            if (!radii || !column || radii->size() < 2 || radii->size() != column->size()) {
                fail(cctx, "needs ring_center_au and ring_sigma_au, or radial_au and column of the same length");
            }
            // In an optically thin line the light per column goes as exp(-E / T) / T,
            // E the upper level's energy over k.
            const toml::array* line_t = (*ct)["line_temperature_k"].as_array();
            const double line_upper = get_double_or(*ct, "line_upper_k", 0.0);
            if (line_t && line_t->size() != radii->size()) {
                fail(cctx, "line_temperature_k must be as long as radial_au");
            }
            std::vector<double> ln_r;
            std::vector<double> ln_c;
            for (size_t k = 0; k < radii->size(); ++k) {
                const auto r = (*radii)[k].value<double>();
                const auto v = (*column)[k].value<double>();
                if (!r || !v || *r <= 0.0 || *v <= 0.0 || (k > 0 && std::log(*r) <= ln_r.back())) {
                    fail(cctx, "radial_au must increase and column be positive");
                }
                double per_column = 1.0;
                if (line_t) {
                    const auto temperature = (*line_t)[k].value<double>();
                    if (!temperature || *temperature <= 0.0) {
                        fail(cctx, "line_temperature_k must be positive");
                    }
                    per_column = std::exp(-line_upper / *temperature) / *temperature;
                }
                ln_r.push_back(std::log(*r));
                ln_c.push_back(std::log(*v * per_column));
            }
            for (int i = 0; i < kDiskRadialCount; ++i) {
                const double x = std::log(disk_radial_au(disk, i));
                if (x <= ln_r.front() || x >= ln_r.back()) {
                    continue; // nothing outside the table
                }
                const size_t k = static_cast<size_t>(std::upper_bound(ln_r.begin(), ln_r.end(), x) - ln_r.begin());
                const double f = (x - ln_r[k - 1]) / (ln_r[k] - ln_r[k - 1]);
                c.column[static_cast<size_t>(i)] = std::exp(ln_c[k - 1] + f * (ln_c[k] - ln_c[k - 1]));
            }
        }
        disk.components.push_back(std::move(c));
    }
    if (disk.thick) {
        const DiskComponent* first = nullptr;
        for (const DiskComponent& c : disk.components) {
            if (c.tau_per_column > 0.0) {
                if (first && (glm::length(first->to_icrf[2] - c.to_icrf[2]) > 1e-9 || first->sigma_au != c.sigma_au)) {
                    fail(ctx, "a thick disk's components with opacity must share a plane and a height");
                }
                first = first ? first : &c;
            }
        }
        if (!first) {
            fail(ctx, "a thick disk needs a component with tau_per_column");
        }
        disk_apply_similarity(disk);
        disk_build_star_depth(disk);
        disk_build_diffuse(disk);
    }
    if (const toml::node* node = t.get("clumps")) {
        const toml::array* clumps = node->as_array();
        if (!clumps || clumps->size() > kDiskMaxClumps) {
            fail(ctx, "clumps must be at most " + std::to_string(kDiskMaxClumps) + " tables ([[disk.clumps]])");
        }
        for (const auto& entry : *clumps) {
            const toml::table* ct = entry.as_table();
            if (!ct) {
                fail(ctx, "clumps must be tables");
            }
            DiskClump clump;
            clump.radius_au = get_double(*ct, "radius_au", ctx);
            clump.sigma_au = get_double(*ct, "sigma_au", ctx);
            clump.azimuth_deg = get_double(*ct, "azimuth_deg", ctx);
            clump.epoch_tdb = parse_time(*ct, "epoch", ctx);
            clump.period_s = get_double(*ct, "period_yr", ctx) * 365.25 * 86400.0;
            clump.sigma_deg = get_double(*ct, "sigma_deg", ctx);
            clump.tail_deg = get_double(*ct, "tail_deg", ctx);
            clump.gain = get_double(*ct, "gain", ctx);
            if (clump.radius_au <= 0.0 || clump.sigma_au <= 0.0 || clump.period_s <= 0.0 || clump.sigma_deg <= 0.0 ||
                clump.tail_deg <= 0.0 || clump.gain <= 0.0) {
                fail(ctx, "a clump needs positive sizes, period and gain");
            }
            disk.clumps.push_back(clump);
        }
    }
    disk.gas_star_gm_km3_s2 = out.bodies[static_cast<size_t>(disk.center)].body_gm_km3_s2;
    if (const toml::node* node = t.get("sources")) {
        const toml::array* sources = node->as_array();
        if (!sources || sources->size() > 4) {
            fail(ctx, "sources must be at most 4 tables ([[disk.sources]])");
        }
        for (const auto& entry : *sources) {
            const toml::table* st = entry.as_table();
            if (!st) {
                fail(ctx, "sources must be tables");
            }
            DiskSource s;
            s.body = body_ref(out, *st, "body", ctx, false);
            s.sigma_au.fill(get_double(*st, "sigma_au", ctx));
            s.sigma_au[static_cast<size_t>(DiskView::Millimeter)] = get_double_or(*st, "millimeter_sigma_au", s.sigma_au[0]);
            s.gain[static_cast<size_t>(DiskView::Scattered)] = get_double_or(*st, "scattered", 0.0);
            s.gain[static_cast<size_t>(DiskView::Infrared)] = get_double_or(*st, "infrared", 0.0);
            s.gain[static_cast<size_t>(DiskView::Millimeter)] = get_double_or(*st, "millimeter", 0.0);
            s.color = srgb_to_linear(glm::dvec3(parse_color(*st, "color", ctx, glm::vec3(1.0f))));
            if (s.sigma_au[0] <= 0.0 || s.sigma_au[static_cast<size_t>(DiskView::Millimeter)] <= 0.0 || s.gain[0] < 0.0 ||
                s.gain[1] < 0.0 || s.gain[2] < 0.0) {
                fail(ctx, "a source needs positive sizes and gains that are not negative");
            }
            disk.sources.push_back(s);
        }
    }
    disk_set_references(disk);
    for (int v = 0; v < kDiskViewCount; ++v) {
        bool seen = false;
        for (const DiskComponent& c : disk.components) {
            seen = seen || c.gain[static_cast<size_t>(v)] > 0.0;
        }
        if (seen && disk.reference[static_cast<size_t>(v)] <= 0.0) {
            fail(ctx, "a view shows nothing at display_reference_au");
        }
    }
}

void Loader::parse_accretion_disk(const toml::table& t, const std::string& ctx, Body& body)
{
    if (body.kind != BodyKind::Star || body.neutron_star || body.pulsation || body.shape ||
        body.shape_after.shape || body.rotor.period_s > 0.0 || body.synchronous_with >= 0 ||
        body.starspots.enabled() || !body.flares.empty()) {
        fail(ctx, "needs a gainer star with its own radius and a disk as its sole surface");
    }
    const double radius = get_double(t, "outer_radius_km", ctx);
    const double height = get_double(t, "half_height_km", ctx);
    const double rim = get_double(t, "rim_temperature_k", ctx);
    const double inner = get_double(t, "inner_temperature_k", ctx);
    const double power = get_double(t, "temperature_power", ctx);
    const double heat = get_double_or(t, "rim_heating_k", 0.0);
    const double width = get_double_or(t, "rim_heating_radius_km", height);
    const double core = body.equatorial_radius_km;
    if (!(height >= core && radius > height && inner >= rim && rim > 0.0 && power > 0.0 && heat >= 0.0 &&
          width > 0.0 && std::isfinite(radius) && std::isfinite(inner) && std::isfinite(power) &&
          std::isfinite(heat) && std::isfinite(width))) {
        fail(ctx, "needs outer radius > half height >= stellar radius, and finite positive temperatures and power");
    }
    m_accretion_companions.emplace_back(static_cast<int>(m_scene->bodies.size()), get_string(t, "companion", ctx));
    AccretionDisk disk = make_accretion_disk(radius, height, core, rim, inner, power, heat, width);
    disk.illustrative_torus = t["illustrative_torus"].value_or(false);
    body.accretion_disk = std::make_shared<const AccretionDisk>(std::move(disk));
    if (!body.accretion_disk->illustrative_torus) {
        body.shape = std::shared_ptr<const ShapeModel>(body.accretion_disk, &body.accretion_disk->mesh);
    }
}

// A star filling its Roche lobe: the mass ratio from the two stars' masses
// (body_gm_km3_s2), the separation from their orbit, which must be circular
// for those masses.
void Loader::build_roche_star(const RocheSpec& spec, Scene& out) const
{
    Body& star = out.bodies[static_cast<size_t>(spec.body)];
    const std::string ctx = "body '" + star.name + "' roche";
    const int c = out.find(spec.companion);
    if (c < 0 || c == spec.body || out.bodies[static_cast<size_t>(c)].kind != BodyKind::Star) {
        fail(ctx, "the companion must be another star");
    }
    const Body& companion = out.bodies[static_cast<size_t>(c)];
    if (star.body_gm_km3_s2 <= 0.0 || companion.body_gm_km3_s2 <= 0.0) {
        fail(ctx, "both stars need body_gm_km3_s2 (their masses)");
    }
    const State s = out.icrf_state_at(spec.body, 0.0);
    const State o = out.icrf_state_at(c, 0.0);
    const State relative{o.position - s.position, o.velocity - s.velocity};
    OrbitElements elements;
    if (!osculating_elements(relative, star.body_gm_km3_s2 + companion.body_gm_km3_s2, &elements) ||
        elements.eccentricity > 1e-3) {
        fail(ctx, "needs a circular orbit around the companion, for the two masses");
    }
    RocheStar params;
    params.mass_ratio = companion.body_gm_km3_s2 / star.body_gm_km3_s2;
    params.separation_km = glm::length(relative.position);
    params.temperature_k = star.temperature_k;
    params.gravity_darkening = spec.gravity_darkening;
    params.albedo = spec.albedo;
    params.companion_radius_km = companion.equatorial_radius_km;
    params.companion_temperature_k = companion.temperature_k;
    auto surface = std::make_shared<const RocheSurface>(make_roche_surface(params));
    star.equatorial_radius_km = surface->l1_km;
    star.equatorial_radius_b_km = surface->side_km;
    star.polar_radius_km = surface->pole_km;
    star.shape = std::shared_ptr<const ShapeModel>(surface, &surface->mesh);
    star.roche = std::move(surface);
    star.synchronous_with = c;
}

// [events.orbit_snapshots]: `body`'s orbit around its parent at several epochs,
// `orbits` = [{ jd_tdb, a_km, e, i_deg, node_deg, arg_peri_deg, label?, newtonian?,
// newtonian_label? }, ...], oldest first, in the mean ecliptic and equinox of J2000.
// With `newtonian`, also that orbit without the relativistic advance since
// `newtonian_from_jd_tdb` (around the parent's GM).
void Loader::parse_orbit_snapshots(const toml::table* t, const std::string& event_ctx, OrbitSnapshots& s,
                                   const Scene& out)
{
    const std::string ctx = event_ctx + ", orbit_snapshots";
    if (!t) {
        fail(ctx, "must be a table");
    }
    s.body = body_ref(out, *t, "body", ctx, false);
    s.center = out.bodies[static_cast<size_t>(s.body)].parent;
    if (s.center < 0) {
        fail(ctx, "the body has no parent to go around");
    }
    const toml::array* orbits = (*t)["orbits"].as_array();
    if (!orbits || orbits->empty()) {
        fail(ctx, "orbits must be a non-empty array of tables");
    }
    bool newtonian = false;
    for (const auto& node : *orbits) {
        const toml::table* o = node.as_table();
        if (!o) {
            fail(ctx, "orbits must be an array of tables");
        }
        OrbitSnapshot snap;
        snap.t_tdb = (get_double(*o, "jd_tdb", ctx) - kJ2000Jd) * kSecondsPerDay;
        if (!s.orbits.empty() && snap.t_tdb <= s.orbits.back().t_tdb) {
            fail(ctx, "orbits must be in time order");
        }
        KeplerElements& el = snap.elements;
        el.a = get_double(*o, "a_km", ctx);
        el.e = get_double(*o, "e", ctx);
        if (el.a <= 0.0 || el.e < 0.0 || el.e >= 1.0) {
            fail(ctx, "each orbit needs a positive a_km and 0 <= e < 1");
        }
        el.i = get_double(*o, "i_deg", ctx) * kDegToRad;
        el.node = get_double(*o, "node_deg", ctx) * kDegToRad;
        el.arg_peri = get_double(*o, "arg_peri_deg", ctx) * kDegToRad;
        snap.label = get_string_or(*o, "label", "");
        snap.newtonian = (*o)["newtonian"].value<bool>().value_or(false);
        snap.newtonian_label = get_string_or(*o, "newtonian_label", "");
        newtonian = newtonian || snap.newtonian;
        s.orbits.push_back(std::move(snap));
    }
    if (newtonian) {
        if (out.bodies[static_cast<size_t>(s.center)].gm_km3_s2 <= 0.0) {
            fail(ctx, "a newtonian orbit needs the parent's gm_km3_s2");
        }
        s.newtonian_from_tdb = (get_double(*t, "newtonian_from_jd_tdb", ctx) - kJ2000Jd) * kSecondsPerDay;
    } else if (t->contains("newtonian_from_jd_tdb")) {
        fail(ctx, "newtonian_from_jd_tdb is for orbits marked newtonian");
    }
}

// [events.ghost]: a Ghost body coasting from `body`'s state just before the burn.
void Loader::parse_event_ghost(const toml::table* t, const std::string& event_ctx, int event, SceneEvent& e,
                               Scene& out)
{
    const std::string ctx = event_ctx + ", ghost";
    if (!t) {
        fail(ctx, "must be a table");
    }
    SceneEvent::Ghost& g = e.ghost;
    g.body = body_ref(out, *t, "body", ctx, false);
    const Body& real = out.bodies[static_cast<size_t>(g.body)];
    // What the ghost coasts around: the parent, or a sibling the spacecraft orbits
    // (e.g. a planet, for a spacecraft that stays a child of the Sun).
    const int center = t->contains("center") ? body_ref(out, *t, "center", ctx, false) : real.parent;
    if (center < 0 || (center != real.parent && out.bodies[static_cast<size_t>(center)].parent != real.parent)) {
        fail(ctx, "the center must be the parent of '" + real.name + "' or a sibling of it");
    }
    const Body& c = out.bodies[static_cast<size_t>(center)];
    CoastGravity gravity;
    // The center's gravity field, if given, is the planet's alone (the moons are far out
    // compared with an insertion near the cloud tops); else its GM, which may include them.
    gravity.mu = c.gm_km3_s2 > 0.0 ? c.gm_km3_s2 : c.body_gm_km3_s2; // e.g. a planet without moons
    if (!c.zonal_harmonics.empty()) {
        // Plus the coasting body's own mass, which its relative motion feels too (a
        // moon's: Dimorphos around Didymos; a spacecraft has none).
        gravity.mu = c.body_gm_km3_s2 + real.body_gm_km3_s2;
        gravity.zonal = c.zonal_harmonics;
        gravity.radius_km = c.gravity_radius_km;
    }
    if (!real.motion || (center != real.parent && !c.motion) || gravity.mu <= 0.0) {
        fail(ctx, "needs a body with an orbit around a center with gm_km3_s2");
    }
    const RelativeMotion relative(*real.motion, center != real.parent ? c.motion.get() : nullptr);
    // Tides of other bodies on the coast around the center (e.g. the Earth's around the Moon).
    if (const toml::node* tides = t->get("tides")) {
        const toml::array* names = tides->as_array();
        if (!names) {
            fail(ctx, "tides must be an array of body names");
        }
        for (const toml::node& node : *names) {
            const auto name = node.value<std::string>();
            const int b = name ? out.find(*name) : -1;
            if (b < 0 || b == center) {
                fail(ctx, "tides must name other bodies of the scene");
            }
            const Body& tb = out.bodies[static_cast<size_t>(b)];
            const double tide_gm = tb.gm_km3_s2 > 0.0 ? tb.gm_km3_s2 : tb.body_gm_km3_s2;
            if (tide_gm <= 0.0) {
                fail(ctx, "the tide of '" + tb.name + "' needs its gm_km3_s2");
            }
            gravity.tides.push_back({tide_gm, [&out, b, center](double time) {
                                         return out.icrf_state_at(b, time).position -
                                                out.icrf_state_at(center, time).position;
                                     }});
        }
    }
    // A table sampled every minute rounds off a burn's sudden start and end
    // over one sample interval: the ghost leaves the real path a minute before
    // the burn, and the delta-v counts from then until a minute after it.
    constexpr double kBurnMarginS = 60.0;
    g.burn_tdb = parse_event_time(*t, ctx, m_scene->calendar);
    g.t_tdb = g.burn_tdb - kBurnMarginS;
    if (!relative.valid_at(g.t_tdb)) {
        fail(ctx, "'" + real.name + "' has no motion just before the burn");
    }
    if (!gravity.zonal.empty()) {
        gravity.pole = out.body_to_icrf(c, g.t_tdb)[2]; // fixed over the ghost's day or so
    }
    const double days = get_double_or(*t, "days", 1.0);
    const double burn_s = get_double_or(*t, "burn_s", 0.0);
    if (days <= 0.0 || burn_s < 0.0) {
        fail(ctx, "days must be positive and burn_s not negative");
    }
    // From the event's start, where it coincides with the real path, if earlier.
    g.start_tdb = std::min(e.t_tdb, g.t_tdb);
    g.end_tdb = g.burn_tdb + days * kSecondsPerDay;
    if (burn_s > 0.0) {
        g.delta_v_span_s = burn_s + 2.0 * kBurnMarginS;
        if (!relative.valid_at(g.t_tdb + g.delta_v_span_s)) {
            fail(ctx, "'" + real.name + "' has no motion just after the burn");
        }
        constexpr double kStepS = 4.0;
        const int steps = std::max(static_cast<int>(std::ceil(g.delta_v_span_s / kStepS)), 1);
        g.delta_v_km_s = unexplained_delta_v(relative, gravity, g.t_tdb, g.delta_v_span_s, steps);
    }

    Body ghost;
    ghost.name = get_string_or(*t, "name", real.name + " (coasting)");
    if (out.find(ghost.name) >= 0) {
        fail(ctx, "the name '" + ghost.name + "' is taken");
    }
    ghost.parent = center;
    ghost.kind = BodyKind::Ghost;
    // Drawn as a ring the size of the body (a moon's ghost) or a dot (a spacecraft's).
    ghost.equatorial_radius_km = ghost.equatorial_radius_b_km = ghost.polar_radius_km =
        real.equatorial_radius_km > 0.0 ? real.equatorial_radius_km : 1.0;
    ghost.color = real.color;
    ghost.orbit_color = parse_color(*t, "orbit_color", ctx, glm::mix(real.orbit_color, glm::vec3(0.55f), 0.6f));
    ghost.trail = TrailMode::History; // drawn whole (Scene::trail)
    ghost.event = event;
    ghost.motion = std::make_unique<CoastMotion>(relative.eval(g.t_tdb), gravity, g.t_tdb, g.start_tdb, g.end_tdb);
    g.ghost = static_cast<int>(out.bodies.size());
    out.bodies.push_back(std::move(ghost));
}

// A pulsation table (tools/cepheid/spips_table.py): '#' comments, a header
// line, then "phase,radius_rsun,teff_k,luminosity_lsun" with ascending phases
// in [0, 1).
void Loader::load_pulsation_table(const std::string& file, const std::string& ctx, Pulsation& out)
{
    std::ifstream in(m_asset_root / file);
    if (!in) {
        fail(ctx, "cannot open " + file);
    }
    std::string line;
    bool header_seen = false;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        if (!header_seen) {
            header_seen = true;
            continue;
        }
        Pulsation::Sample sample;
        if (std::sscanf(line.c_str(), "%lf,%lf,%lf,%lf", &sample.phase, &sample.radius_km, &sample.temperature_k,
                        &sample.luminosity_solar) != 4) {
            fail(ctx, file + ": bad line '" + line + "'");
        }
        sample.radius_km *= kSunRadiusKm;
        if (sample.phase < 0.0 || sample.phase >= 1.0 ||
            (!out.samples.empty() && sample.phase <= out.samples.back().phase) || sample.radius_km <= 0.0 ||
            sample.temperature_k <= 0.0) {
            fail(ctx, file + ": phases must ascend in [0, 1), radii and temperatures be positive");
        }
        out.samples.push_back(sample);
    }
    if (out.samples.size() < 2) {
        fail(ctx, file + ": needs at least two phases");
    }
}

void Loader::parse_nbody(const toml::table& t, Scene& out)
{
    const std::string ctx = "nbody";
    const double epoch = t.contains("epoch_jd_tdb")
                             ? (get_double(t, "epoch_jd_tdb", ctx) - kJ2000Jd) * kSecondsPerDay
                             : tdb_from_julian_year(get_double(t, "epoch_year", ctx));
    double span[2];
    get_array(t, "span_years", ctx, span, 2, 2);
    const double step = get_double(t, "step_days", ctx) * kSecondsPerDay;
    const double knots_per_orbit = get_double_or(t, "knots_per_orbit", 0.0);

    const toml::array* members = t["members"].as_array();
    if (!members || members->empty()) {
        fail(ctx, "needs [[nbody.members]]");
    }

    std::vector<int> body_of;
    std::vector<NBodyParticle> particles;
    std::vector<double> period_of; // initial osculating period around the relative_to centre (0: none)
    std::vector<double> knots_of;  // the member's own knots_per_orbit (0: the scene's)
    auto member_index = [&](const std::string& name, const std::string& mctx) {
        const int b = out.find(name);
        for (size_t k = 0; k < body_of.size(); ++k) {
            if (body_of[k] == b) {
                return k;
            }
        }
        fail(mctx, "'" + name + "' must be an earlier nbody member");
    };
    auto barycenter = [&](const std::vector<size_t>& idx) {
        State s;
        double gm = 0.0;
        for (size_t k : idx) {
            s.position += particles[k].position * particles[k].gm;
            s.velocity += particles[k].velocity * particles[k].gm;
            gm += particles[k].gm;
        }
        return std::make_pair(State{s.position / gm, s.velocity / gm}, gm);
    };

    for (const auto& node : *members) {
        const toml::table* m = node.as_table();
        if (!m) {
            fail(ctx, "members must be tables");
        }
        const std::string name = get_string(*m, "body", ctx + " member");
        const std::string mctx = "nbody member '" + name + "'";
        const int b = out.find(name);
        // The root may take part as the fixed origin (e.g. a planet host star);
        // every other member is a child of the root with orbit type "nbody".
        const bool is_root = b == 0;
        if (b < 0 ||
            (!is_root && std::find(m_nbody_bodies.begin(), m_nbody_bodies.end(), b) == m_nbody_bodies.end())) {
            fail(mctx, "must be the root or a body with orbit type \"nbody\"");
        }
        if ((!is_root && out.bodies[static_cast<size_t>(b)].parent != 0) || out.bodies[0].motion) {
            fail(mctx, "nbody bodies must be children of a fixed root");
        }

        NBodyParticle p;
        const double body_gm = out.bodies[static_cast<size_t>(b)].gm_km3_s2;
        p.gm = m->contains("gm_km3_s2") || body_gm <= 0.0 ? get_double(*m, "gm_km3_s2", mctx) : body_gm;
        if (out.bodies[static_cast<size_t>(b)].body_gm_km3_s2 <= 0.0) {
            out.bodies[static_cast<size_t>(b)].body_gm_km3_s2 = p.gm;
        }
        double period = 0.0;
        auto osculating_period = [](const State& relative, double gm_pair) {
            const double energy =
                0.5 * glm::dot(relative.velocity, relative.velocity) - gm_pair / glm::length(relative.position);
            if (energy >= 0.0) {
                return 0.0;
            }
            const double a = -gm_pair / (2.0 * energy);
            return kTwoPi * std::sqrt(a * a * a / gm_pair);
        };
        std::vector<size_t> rel;
        if (const toml::array* r = (*m)["relative_to"].as_array()) {
            for (const auto& n : *r) {
                rel.push_back(member_index(n.value_or(std::string()), mctx));
            }
        }
        if (const toml::table* ss = (*m)["sky_state"].as_table()) {
            // Barycentric Cartesian state as photodynamical codes (e.g. ELC) publish
            // it: x and y on the sky, z toward the observer; x points to position
            // angle node_deg (north through east), y 90 deg further. au, au/day.
            if (!rel.empty() || is_root) {
                fail(mctx, "sky_state is barycentric: no relative_to, and not for the root");
            }
            double pos[3];
            double vel[3];
            double sky[2];
            get_array(*ss, "position_au", mctx, pos, 3, 3);
            get_array(*ss, "velocity_au_per_day", mctx, vel, 3, 3);
            get_array(*ss, "sky_ra_dec_deg", mctx, sky, 2, 2);
            const double ra = sky[0] * kDegToRad;
            const double dec = sky[1] * kDegToRad;
            const double pa = get_double_or(*ss, "node_deg", 0.0) * kDegToRad;
            const glm::dvec3 north(-std::sin(dec) * std::cos(ra), -std::sin(dec) * std::sin(ra), std::cos(dec));
            const glm::dvec3 east(-std::sin(ra), std::cos(ra), 0.0);
            const glm::dvec3 x = north * std::cos(pa) + east * std::sin(pa);
            const glm::dvec3 y = east * std::cos(pa) - north * std::sin(pa);
            const glm::dmat3 to_icrf(x, y, glm::cross(x, y)); // x cross y points at the observer
            p.position = to_icrf * glm::dvec3(pos[0], pos[1], pos[2]) * kAuKm;
            p.velocity = to_icrf * glm::dvec3(vel[0], vel[1], vel[2]) * (kAuKm / kSecondsPerDay);
            // For knot thinning: the orbit around the earlier members (Jacobi-like).
            if (!particles.empty()) {
                std::vector<size_t> all(particles.size());
                for (size_t k = 0; k < all.size(); ++k) {
                    all[k] = k;
                }
                const auto [center, gm_center] = barycenter(all);
                period = osculating_period({p.position - center.position, p.velocity - center.velocity},
                                           gm_center + p.gm);
            }
        } else if (!rel.empty()) {
            const auto [center, gm_center] = barycenter(rel);
            const double gm_pair = gm_center + p.gm;
            State relative;
            if (const toml::table* vo = (*m)["visual_orbit"].as_table()) {
                relative = visual_orbit_state(parse_visual_orbit(*vo, mctx), gm_pair, epoch);
            } else if (const toml::table* to = (*m)["transit_orbit"].as_table()) {
                const VisualOrbit orbit = visual_orbit_from_transit(parse_transit_orbit(*to, mctx), gm_pair);
                relative = visual_orbit_state(orbit, gm_pair, epoch);
            } else if (const toml::table* gs = (*m)["galactic_state"].as_table()) {
                double pos[3];
                double vel[3];
                get_array(*gs, "position_pc", mctx, pos, 3, 3);
                get_array(*gs, "velocity_km_s", mctx, vel, 3, 3);
                const glm::dmat3 g = galactic_to_icrf();
                relative.position = g * glm::dvec3(pos[0], pos[1], pos[2]) * kParsecKm;
                relative.velocity = g * glm::dvec3(vel[0], vel[1], vel[2]);
            } else if (const toml::table* is = (*m)["icrf_state"].as_table()) {
                // Cartesian state as JPL Horizons gives it (ICRF, km, km/s).
                double pos[3];
                double vel[3];
                get_array(*is, "position_km", mctx, pos, 3, 3);
                get_array(*is, "velocity_km_s", mctx, vel, 3, 3);
                relative.position = glm::dvec3(pos[0], pos[1], pos[2]);
                relative.velocity = glm::dvec3(vel[0], vel[1], vel[2]);
            } else {
                fail(mctx,
                     "relative members need [visual_orbit], [transit_orbit], [galactic_state] or [icrf_state]");
            }
            p.position = center.position + relative.position;
            p.velocity = center.velocity + relative.velocity;
            period = osculating_period(relative, gm_pair);
        } else if (is_root && !body_of.empty()) {
            fail(mctx, "the root must be the first member");
        }
        body_of.push_back(b);
        particles.push_back(p);
        period_of.push_back(period);
        // A very eccentric orbit needs more knots than the scene's default to
        // follow its perihelion passage.
        const double own_knots = get_double_or(*m, "knots_per_orbit", 0.0);
        if (own_knots < 0.0) {
            fail(mctx, "knots_per_orbit must not be negative");
        }
        knots_of.push_back(own_knots);
    }
    const bool root_member = body_of.front() == 0;
    if (body_of.size() != m_nbody_bodies.size() + (root_member ? 1 : 0)) {
        fail(ctx, "every body with orbit type \"nbody\" must be listed as a member");
    }

    // Positions are reported relative to the barycentre of the `origin` members.
    NBodyOptions options;
    options.order = static_cast<int>(get_double_or(t, "order", 4.0));
    if (options.order != 4 && options.order != 6) {
        fail(ctx, "order must be 4 or 6");
    }
    if (const toml::array* o = t["origin"].as_array()) {
        for (const auto& n : *o) {
            options.origin.push_back(member_index(n.value_or(std::string()), ctx + " origin"));
        }
    }
    if (options.origin.empty()) {
        for (size_t k = 0; k < particles.size(); ++k) {
            options.origin.push_back(k);
        }
    }
    // The root does not move, so it must be the origin.
    const bool root_is_origin = root_member && options.origin.size() == 1 && options.origin[0] == 0;
    if (root_member && !root_is_origin) {
        fail(ctx, "when the root is a member, origin must be [root]");
    }

    // Thin the output to about knots_per_orbit knots per revolution of each
    // member; members without an orbit of their own get the densest stride.
    const bool own_knots = std::any_of(knots_of.begin(), knots_of.end(), [](double k) { return k > 0.0; });
    if (knots_per_orbit > 0.0 || own_knots) {
        auto stride_for = [&](double period, double knots) {
            return knots > 0.0 ? std::max(1, static_cast<int>(period / (knots * step))) : 1;
        };
        int densest = 0;
        for (size_t k = 0; k < period_of.size(); ++k) {
            if (period_of[k] > 0.0) {
                const int s = stride_for(period_of[k], knots_of[k] > 0.0 ? knots_of[k] : knots_per_orbit);
                densest = densest == 0 ? s : std::min(densest, s);
            }
        }
        for (size_t k = 0; k < period_of.size(); ++k) {
            const double knots = knots_of[k] > 0.0 ? knots_of[k] : knots_per_orbit;
            options.stride.push_back(period_of[k] > 0.0 ? stride_for(period_of[k], knots) : std::max(1, densest));
        }
    }

    auto knots = integrate_nbody(particles, epoch, tdb_from_julian_year(span[0]), tdb_from_julian_year(span[1]),
                                 step, options);
    for (size_t i = 0; i < particles.size(); ++i) {
        if (body_of[i] == 0) {
            continue; // the root stays at the origin
        }
        auto table = std::make_shared<EphemerisTable>();
        table->set_knots(std::move(knots[i]));
        // Around a single central star, the osculating orbit makes a smooth trail.
        const double parent_gm = root_is_origin ? particles[0].gm + particles[i].gm : 0.0;
        Body& body = out.bodies[static_cast<size_t>(body_of[i])];
        body.motion = std::make_unique<EphemerisMotion>(std::move(table), nullptr, Extrapolation::None, parent_gm);
    }
}

} // namespace

bool load_scene_string(std::string_view text, std::string_view source_name, Scene& out, std::string* error,
                       const std::filesystem::path& asset_root)
{
    try {
        const toml::table root = toml::parse(text, source_name);
        Loader(asset_root).parse(root, out);
        return true;
    } catch (const toml::parse_error& e) {
        if (error) {
            std::ostringstream msg;
            msg << source_name << ":" << e.source().begin.line << ": " << e.description();
            *error = msg.str();
        }
    } catch (const SchemaError& e) {
        if (error) {
            *error = std::string(source_name) + ": " + e.message;
        }
    }
    return false;
}

bool load_scene_file(const std::filesystem::path& path, Scene& out, std::string* error)
{
    std::ifstream file(path, std::ios::binary);
    if (!file) {
        if (error) {
            *error = "cannot open " + path.string();
        }
        return false;
    }
    std::ostringstream ss;
    ss << file.rdbuf();
    // Scenes live in <assets>/scenes/; other asset paths are relative to <assets>.
    return load_scene_string(ss.str(), path.string(), out, error, path.parent_path().parent_path());
}

} // namespace astraxis
