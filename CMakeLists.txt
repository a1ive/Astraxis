cmake_minimum_required(VERSION 3.28)

project(Astraxis VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(VCLTL)
include(Dependencies)
include(Shaders)

function(astraxis_set_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /permissive- /utf-8)
        # Allow portable C library calls (sscanf, ...) without the *_s variants.
        target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    target_compile_definitions(${target} PUBLIC GLM_FORCE_DEPTH_ZERO_TO_ONE GLM_FORCE_RIGHT_HANDED)
endfunction()

# --- Simulation library (core / ephem / scene): no SDL or GPU dependencies ---

add_library(astraxis_sim STATIC
    src/core/color.cpp
    src/core/color.hpp
    src/core/math.hpp
    src/core/sim_clock.hpp
    src/core/time.cpp
    src/core/time.hpp
    src/ephem/coast.cpp
    src/ephem/coast.hpp
    src/ephem/element_table.cpp
    src/ephem/element_table.hpp
    src/ephem/ephemeris.cpp
    src/ephem/ephemeris.hpp
    src/ephem/kerr_geodesic.cpp
    src/ephem/kerr_geodesic.hpp
    src/ephem/kerr_lens.cpp
    src/ephem/kerr_lens.hpp
    src/ephem/kerr_null.cpp
    src/ephem/kerr_null.hpp
    src/ephem/riaf.cpp
    src/ephem/riaf.hpp
    src/ephem/jet.cpp
    src/ephem/jet.hpp
    src/ephem/schwarzschild_light.cpp
    src/ephem/schwarzschild_light.hpp
    src/ephem/kerr_orbit.cpp
    src/ephem/kerr_orbit.hpp
    src/ephem/nbody.cpp
    src/ephem/nbody.hpp
    src/ephem/post_keplerian.cpp
    src/ephem/post_keplerian.hpp
    src/ephem/visual_orbit.cpp
    src/ephem/visual_orbit.hpp
    src/ephem/jpl_approx_planet.cpp
    src/ephem/jpl_approx_planet.hpp
    src/ephem/kepler.cpp
    src/ephem/kepler.hpp
    src/ephem/mean_element_orbit.cpp
    src/ephem/mean_element_orbit.hpp
    src/ephem/motion.hpp
    src/scene/refraction.cpp
    src/scene/refraction.hpp
    src/scene/relief.hpp
    src/scene/corona.cpp
    src/scene/corona.hpp
    src/scene/accretion_disk.cpp
    src/scene/accretion_disk.hpp
    src/scene/disk.cpp
    src/scene/flares.cpp
    src/scene/flares.hpp
    src/scene/disk.hpp
    src/scene/aurora.cpp
    src/scene/aurora_model.cpp
    src/scene/jovian_aurora.cpp
    src/scene/saturn_aurora.cpp
    src/scene/aurora_map.cpp
    src/scene/aurora.hpp
    src/scene/camera.cpp
    src/scene/camera.hpp
    src/scene/camera_director.cpp
    src/scene/camera_director.hpp
    src/scene/comet.cpp
    src/scene/habitable_zone.cpp
    src/scene/habitable_zone.hpp
    src/scene/hr_diagram.cpp
    src/scene/hr_diagram.hpp
    src/scene/impact.cpp
    src/scene/impact.hpp
    src/scene/comet.hpp
    src/scene/label_layout.cpp
    src/scene/label_layout.hpp
    src/scene/lensing.cpp
    src/scene/lensing.hpp
    src/scene/magnetic_field.cpp
    src/scene/magnetic_field.hpp
    src/scene/magnetosphere.cpp
    src/scene/magnetosphere.hpp
    src/scene/orbit_snapshot.cpp
    src/scene/orbit_snapshot.hpp
    src/scene/pulsar.cpp
    src/scene/pulsar.hpp
    src/scene/light_curve.cpp
    src/scene/light_curve.hpp
    src/scene/nebula.cpp
    src/scene/nebula.hpp
    src/scene/pinwheel.cpp
    src/scene/pinwheel.hpp
    src/scene/roche.cpp
    src/scene/roche.hpp
    src/scene/scene.cpp
    src/scene/scene.hpp
    src/scene/scene_loader.cpp
    src/scene/scene_loader.hpp
    src/scene/shape_model.cpp
    src/scene/shape_model.hpp
    src/scene/simulation.cpp
    src/scene/simulation.hpp
    src/scene/star_catalog.cpp
    src/scene/star_catalog.hpp
)
target_include_directories(astraxis_sim PUBLIC src)
target_link_libraries(astraxis_sim PUBLIC glm::glm-header-only PRIVATE tomlplusplus::tomlplusplus)
astraxis_set_warnings(astraxis_sim)

# --- Settings (config.toml): no SDL or GPU, shared with the launchers -------

add_library(astraxis_settings STATIC
    src/app/settings.cpp
    src/app/settings.hpp
    src/render/post_settings.hpp
    src/view/view_options.hpp
)
target_include_directories(astraxis_settings PUBLIC src)
target_link_libraries(astraxis_settings PRIVATE tomlplusplus::tomlplusplus)
astraxis_set_warnings(astraxis_settings)

# --- Shaders ---------------------------------------------------------------

astraxis_add_shaders(astraxis_shaders
    shaders/atmosphere.vert.hlsl
    shaders/atmosphere.frag.hlsl
    shaders/corona.frag.hlsl
    shaders/corona_composite.frag.hlsl
    shaders/disk.frag.hlsl
    shaders/disk_composite.frag.hlsl
    shaders/aurora.frag.hlsl
    shaders/beam.vert.hlsl
    shaders/beam.frag.hlsl
    shaders/belt.vert.hlsl
    shaders/belt.frag.hlsl
    shaders/bloom_downsample.frag.hlsl
    shaders/black_hole.frag.hlsl
    shaders/black_hole_composite.frag.hlsl
    shaders/black_hole_resolve.frag.hlsl
    shaders/black_hole_cached.frag.hlsl
    shaders/neutron_star.frag.hlsl
    shaders/jet.frag.hlsl
    shaders/milky_way.frag.hlsl
    shaders/bloom_upsample.frag.hlsl
    shaders/body.vert.hlsl
    shaders/body.frag.hlsl
    shaders/comet.frag.hlsl
    shaders/dust.vert.hlsl
    shaders/dust.frag.hlsl
    shaders/composite.frag.hlsl
    shaders/fullscreen.vert.hlsl
    shaders/plume.vert.hlsl
    shaders/plume.frag.hlsl
    shaders/impact_plume.frag.hlsl
    shaders/impact_scar.frag.hlsl
    shaders/orbit_line.vert.hlsl
    shaders/orbit_line.frag.hlsl
    shaders/nebula.vert.hlsl
    shaders/pinwheel.vert.hlsl
    shaders/accretion_glow.vert.hlsl
    shaders/splat_composite.frag.hlsl
    shaders/ring.vert.hlsl
    shaders/ring.frag.hlsl
    shaders/habitable_zone.vert.hlsl
    shaders/habitable_zone.frag.hlsl
    shaders/starfield.vert.hlsl
    shaders/starfield.frag.hlsl
    shaders/sun.vert.hlsl
    shaders/sun.frag.hlsl
)

# --- Executable ------------------------------------------------------------

add_executable(astraxis
    src/app/main.cpp
    src/app/app.cpp
    src/app/app.hpp
    src/app/app_ui.cpp
    src/app/captions.cpp
    src/app/captions.hpp
    src/app/hr_diagram_overlay.cpp
    src/app/hr_diagram_overlay.hpp
    src/app/label_overlay.cpp
    src/app/label_overlay.hpp
    src/app/light_curve_overlay.cpp
    src/app/light_curve_overlay.hpp
    src/app/scene_host.cpp
    src/app/scene_host.hpp
    src/app/scene_list.cpp
    src/app/scene_list.hpp
    src/app/screensaver.cpp
    src/app/screensaver.hpp
    src/platform/paths.cpp
    src/platform/paths.hpp
    src/platform/power_monitor.cpp
    src/platform/power_monitor.hpp
    src/platform/window.cpp
    src/platform/window.hpp
    src/render/atmosphere_pass.cpp
    src/render/atmosphere_pass.hpp
    src/render/corona_pass.cpp
    src/render/corona_pass.hpp
    src/render/corona_uniforms.hpp
    src/render/disk_pass.cpp
    src/render/disk_pass.hpp
    src/render/disk_uniforms.hpp
    src/render/aurora_pass.cpp
    src/render/aurora_pass.hpp
    src/render/beam_pass.cpp
    src/render/beam_pass.hpp
    src/render/belt_pass.cpp
    src/render/belt_pass.hpp
    src/render/black_hole_bounds.hpp
    src/render/black_hole_pass.cpp
    src/render/black_hole_pass.hpp
    src/render/jet_pass.cpp
    src/render/jet_pass.hpp
    src/render/jet_uniforms.hpp
    src/render/black_hole_uniforms.hpp
    src/render/neutron_star_uniforms.hpp
    src/render/body_pass.cpp
    src/render/body_pass.hpp
    src/render/comet_pass.cpp
    src/render/comet_pass.hpp
    src/render/accretion_glow_pass.cpp
    src/render/accretion_glow_pass.hpp
    src/render/dust_pass.cpp
    src/render/dust_pass.hpp
    src/render/gpu_buffer.cpp
    src/render/gpu_buffer.hpp
    src/render/gpu_device.cpp
    src/render/gpu_device.hpp
    src/render/habitable_zone_pass.cpp
    src/render/habitable_zone_pass.hpp
    src/render/offscreen_output.cpp
    src/render/offscreen_output.hpp
    src/render/orbit_line_pass.cpp
    src/render/nebula_pass.cpp
    src/render/nebula_pass.hpp
    src/render/orbit_line_pass.hpp
    src/render/pinwheel_pass.cpp
    src/render/pinwheel_pass.hpp
    src/render/impact_pass.cpp
    src/render/impact_pass.hpp
    src/render/plume_pass.cpp
    src/render/plume_pass.hpp
    src/render/post_process.cpp
    src/render/post_process.hpp
    src/render/render_output.cpp
    src/render/render_output.hpp
    src/render/render_profile.hpp
    src/render/scene_targets.cpp
    src/render/scene_targets.hpp
    src/render/ring_pass.cpp
    src/render/ring_pass.hpp
    src/render/shader.cpp
    src/render/shader.hpp
    src/render/splat_pass.cpp
    src/render/splat_pass.hpp
    src/render/texture.cpp
    src/render/texture.hpp
    src/render/starfield_pass.cpp
    src/render/starfield_pass.hpp
    src/render/sun_pass.cpp
    src/render/sun_pass.hpp
    src/view/scene_renderer.cpp
    src/view/scene_renderer.hpp
)

target_link_libraries(astraxis PRIVATE
    astraxis_sim
    astraxis_settings
    SDL3::SDL3
    imgui
    stb
    astraxis_shaders
)
astraxis_set_warnings(astraxis)

if(WIN32)
    # The manifest declares Windows 8-11 support: the wallpaper's layered child
    # windows need it.
    target_sources(astraxis PRIVATE res/astraxis.rc res/astraxis.manifest)
    # The live wallpaper and the settings dialog (/c) (Windows only).
    target_sources(astraxis PRIVATE
        res/settings_dialog.rc
        src/app/settings_dialog.cpp
        src/app/settings_dialog.hpp
        src/app/wallpaper.cpp
        src/app/wallpaper.hpp
        src/platform/tray_icon.cpp
        src/platform/tray_icon.hpp
        src/platform/wallpaper_layer.cpp
        src/platform/wallpaper_layer.hpp
    )
    target_include_directories(astraxis PRIVATE res)
    target_link_libraries(astraxis PRIVATE comctl32 dwmapi wtsapi32)

    # astraxis_wallpaper.exe: the wallpaper's settings dialog and launcher.
    add_executable(astraxis_wallpaper WIN32
        src/app/settings_dialog.cpp
        src/app/settings_dialog.hpp
        src/app/wallpaper_launcher.cpp
        src/platform/paths.cpp
        src/platform/paths.hpp
        src/platform/window.cpp
        src/platform/window.hpp
        res/astraxis.rc
        res/astraxis.manifest
        res/settings_dialog.rc
    )
    target_include_directories(astraxis_wallpaper PRIVATE res)
    target_link_libraries(astraxis_wallpaper PRIVATE astraxis_settings SDL3::SDL3 comctl32)
    astraxis_set_warnings(astraxis_wallpaper)
    # Built with astraxis, into the same directory (it starts astraxis.exe next to it).
    add_dependencies(astraxis astraxis_wallpaper)
endif()

# Runtime assets (scenes, star catalog, textures) live next to the executable.
add_custom_command(TARGET astraxis POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E copy_directory_if_different
            "${CMAKE_CURRENT_SOURCE_DIR}/assets" "$<TARGET_FILE_DIR:astraxis>/assets"
    COMMENT "Copying assets"
)

if(WIN32)
    # The screensaver is the same program: Windows runs .scr files with /s, /p or /c.
    add_custom_command(TARGET astraxis POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
                "$<TARGET_FILE:astraxis>" "$<TARGET_FILE_DIR:astraxis>/astraxis.scr"
        COMMENT "Copying astraxis.scr"
    )
endif()

if(MSVC)
    # No console window in Release; keep it in Debug for log output.
    set_target_properties(astraxis PROPERTIES
        WIN32_EXECUTABLE $<CONFIG:Release>
        VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    )
    set_property(DIRECTORY PROPERTY VS_STARTUP_PROJECT astraxis)
endif()

# --- Tests -----------------------------------------------------------------

enable_testing()

add_executable(astraxis_tests
    tests/test_main.cpp
    tests/test_util.cpp
    tests/test_util.hpp
    tests/appearance_tests.cpp
    tests/core_tests.cpp
    tests/ephem_tests.cpp
    tests/mission_tests.cpp
    tests/planet_scene_tests.cpp
    tests/relativity_tests.cpp
    tests/scene_tests.cpp
    tests/settings_tests.cpp
    tests/shape_tests.cpp
    tests/stellar_system_tests.cpp
    tests/trans_neptunian_tests.cpp
)
# stb: the tests read the baked relief maps.
target_link_libraries(astraxis_tests PRIVATE astraxis_sim astraxis_settings stb)
target_compile_definitions(astraxis_tests PRIVATE ASTRAXIS_ASSET_DIR="${CMAKE_CURRENT_SOURCE_DIR}/assets")
astraxis_set_warnings(astraxis_tests)
add_test(NAME astraxis_tests COMMAND astraxis_tests)
add_executable(astraxis_lens_tests tests/lens_render_tests.cpp)
target_link_libraries(astraxis_lens_tests PRIVATE astraxis_sim)
astraxis_set_warnings(astraxis_lens_tests)
add_test(NAME astraxis_lens_tests COMMAND astraxis_lens_tests)

if(WIN32)
    # Checks the wallpaper layer without a GPU (e.g. in a virtual machine with
    # an older Windows): GDI windows in place of the wallpaper's.
    add_executable(astraxis_layer_probe
        tests/layer_probe.cpp
        src/platform/wallpaper_layer.cpp
        src/platform/wallpaper_layer.hpp
        res/astraxis.manifest
    )
    target_include_directories(astraxis_layer_probe PRIVATE src)
    target_link_libraries(astraxis_layer_probe PRIVATE SDL3::SDL3 dwmapi)
    astraxis_set_warnings(astraxis_layer_probe)
endif()
