# Third-Party Notices

Astraxis is licensed under GPL-3.0-or-later (see [LICENSE](LICENSE)). It includes or is derived from the third-party components and data listed below, which remain under their own licenses.

## Software

| Component | Version | License | Source |
|---|---|---|---|
| VC-LTL5 (optional Windows runtime) | v5.3.1 | EPL-2.0 | <https://github.com/Chuyu-Team/VC-LTL5/tree/v5.3.1> |
| SDL3 | release-3.4.22 | Zlib | <https://github.com/libsdl-org/SDL> |
| GLM | 1.0.3 | MIT (or Happy Bunny License) | <https://github.com/g-truc/glm> |
| Dear ImGui | v1.93.1 | MIT | <https://github.com/ocornut/imgui> |
| ProggyClean / ProggyForever fonts (embedded in Dear ImGui) | — | MIT | <https://github.com/bluescan/proggyfonts>, <https://github.com/ocornut/proggyforever> |
| toml++ | v3.5.1 | MIT | <https://github.com/marzer/tomlplusplus> |
| stb_image | commit 2186693 | MIT (or Public Domain) | <https://github.com/nothings/stb> |
| Orbit-Simulate-Part-For-Toward-Astral-Harbor | — | Apache-2.0 | <https://github.com/Jessie-na/Orbit-Simulate-Part-For-Toward-Astral-Harbor> |

The Kerr-metric geodesic integrator (`src/ephem/kerr_geodesic.hpp`, `src/ephem/kerr_geodesic.cpp`) is a modified C++ port of `RelativityMath.cs` and `GRPhysicsJob.cs` from Orbit-Simulate-Part-For-Toward-Astral-Harbor.

## Data

Per-file details, original download URLs and processing steps are in each directory's `SOURCES.md`.

| Files | Source | License / attribution |
|---|---|---|
| `src/scene/habitable_zone.cpp` (hot-star flux coefficients) | Ramses M. Ramirez (2018), *A More Comprehensive Habitable Zone for Finding Life on Other Planets*, Geosciences 8, 280, Table 1, https://doi.org/10.3390/geosciences8080280 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The fitted fluxes are scaled to match the Kopparapu 2014 limits at 7200 K. |
| `assets/geomag/field_uranus_ah5.txt`, `field_neptune_o8.txt`, `field_jupiter_jrm33.txt`, `field_saturn_cassini11.txt`, `field_mercury_anderson2012.txt`, `field_ganymede_weber2022.txt` | Gauss coefficients of the published field models (Herbert 2009; Connerney et al. 1991, 2022; Dougherty et al. 2018; Anderson et al. 2012; Weber et al. 2022), as tabulated by libinternalfield, commit `9a6b6e5` | Published coefficients, cited as facts in `assets/geomag/SOURCES.md`, which gives each paper's terms (JRM33: CC BY-NC 4.0; the others: journal subscription terms). The tabulation of libinternalfield is MIT, Copyright (c) 2022 Dr Matt James |
| `assets/geomag/field_earth_igrf14.txt` | IGRF-14, IAGA Working Group V-MOD | Public model; cited in `assets/geomag/SOURCES.md` |
| `assets/geomag/mars_br.fieldmap` | Computed from the Mars crustal field model of Morschhauser et al. 2014, coefficients archived by M. Wieczorek (doi:10.5281/zenodo.3876495) | CC BY 4.0 |
| `assets/geomag/jupiter_br.fieldmap`, `jupiter_br_deep.fieldmap` | Computed from JRM33 (Connerney et al. 2022), as above | As `field_jupiter_jrm33.txt` |
| `assets/geomag/moon_br.fieldmap` | Computed from the lunar field model of Tsunakawa et al. 2015, spherical harmonic expansion by M. Wieczorek (doi:10.5281/zenodo.3873648) | CC BY 4.0 |
| `assets/geomag/earth_b.fieldmap` | Computed from IGRF-14 | As `field_earth_igrf14.txt` |
| `assets/geomag/sun_hmi_synoptic.txt` | Spherical-harmonic coefficients computed by `tools/geomag/sun_synoptic_bake.py` from the SDO/HMI radial-field synoptic maps with the poles filled (hmi.Synoptic_Mr_polfil_720s, Sun et al. 2011), http://jsoc.stanford.edu/data/hmi/synoptic/ | The maps are CC0 1.0 (FITS `LICENSE` keyword); courtesy of NASA/SDO and the HMI science team. A value-added product of this project, not an HMI data product |
| `assets/geomag/jupiter_solar_wind.bin`, `saturn_solar_wind.bin`, `uranus_solar_wind.bin` | Hourly solar wind at Jupiter, Saturn and Uranus modelled by MSWIM2D (Keebler et al. 2022, ApJS 260, 43, doi:10.3847/1538-4365/ac67eb; University of Michigan CSEM, https://csem.engin.umich.edu/MSWIM2D/), driven by NASA OMNIWeb, MIDL, STEREO and Solar Orbiter data; converted by `tools/geomag/mswim2d_bake.py` (dynamic pressure and speed only) | MIT, CSEM-MSWIM2D (Copyright (c) 2026 Connor DiMarco). Cite Keebler et al. 2022. Processing in `assets/geomag/SOURCES.md` |
| `assets/geomag/solar_wind.bin` | Hourly OMNI2 solar wind at the Earth, 1963 on, NASA GSFC Space Physics Data Facility (https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/; King & Papitashvili 2005, JGR 110, A02104), converted by `tools/geomag/solar_wind_bake.py` (flow pressure, Bz in GSM and speed only) | U.S. Government work, public domain; SPDF asks for an acknowledgement of the GSFC/SPDF OMNIWeb service and OMNI data. Coverage and processing in `assets/geomag/SOURCES.md` |
| `assets/geomag/earth_crust_br.fieldmap` | Computed from the lithospheric field model of Thebault, Hulot, Langlais & Vigneron 2021, https://doi.org/10.5281/zenodo.5546528 | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Changes: the radial field on the ellipsoid, degrees 16-1050, saturated at 600 nT and compressed to 8 bits by `tools/geomag/field_map_bake.py` |
| `assets/geomag/uranus_br.fieldmap`, `neptune_br.fieldmap` | Computed from AH5 (Herbert 2009) and O8 (Connerney et al. 1991), as above | As `field_uranus_ah5.txt`, `field_neptune_o8.txt` |
| `assets/geomag/jupiter_flux_tubes.bin` | Numerical JRM33 + CON2020 field lines computed offline with JupiterMag 1.5.1, as `jupiter_footprints.txt`, with a travel-time shape from the plasma sheet of Bagenal & Delamere 2011 (published formulae) fitted to the lead angles of Hue et al. 2023, and the same field at the moons; `tools/geomag/jupiter_flux_tube_bake.py` | As `jupiter_footprints.txt` |
| `assets/ephem/{wmap,chandra}_geo.eph` | JPL Horizons geometric vectors: NASA/GSFC WMAP MAP_Mission_20090417; CFA Chandra navigation | Numerical scientific facts; credit NASA/GSFC, NASA/JPL-Caltech and the Harvard-Smithsonian Center for Astrophysics. Adaptive Hermite (WMAP) and Kepler-relative Hermite (Chandra) tables; coverage and processing in `assets/ephem/SOURCES.md` |
| `assets/ephem/{spitzer,herschel,planck}_geo.eph` | JPL Horizons geometric vectors: NASA/JPL Spitzer navigation, ESA/IPAC Herschel H20140117_0001 and Planck P20131024_0001 | Numerical scientific facts; credit NASA/JPL-Caltech and ESA/IPAC. Converted to AXEPH1 with adaptive Hermite interpolation; coverage, predictions and processing in `assets/ephem/SOURCES.md` |
| `assets/scenes/space_telescopes.toml` (Hubble orbit) | ESA/Hubble fact sheet (nominal initial orbit); Earth J2 from Turbe et al. 2007, NASA NTRS 20070038369, Table 1 | Published numerical facts; illustrative phase and node chosen by this project. Source paper: U.S. Government work, public use permitted (NTRS). No source images or spacecraft models included |
| `assets/corona/SOURCES.md`, solar corona and atmospheric refraction models | Leblanc, Dulk & Bougeret density profile; Inhester finite-disk Thomson scattering; NASA/NOAA cycle dates; IAU solar orientation; Ciddor standard-air refractivity (NIST); Garcia Munoz et al. lunar-eclipse radiative transport | Independently implemented formulas and published numerical facts; project code GPL-3.0-or-later. No paper figures, solar images or SILSO time series included. Attribution and processing in `assets/corona/SOURCES.md` |
| `assets/ephem/bepi_mio.eph` | Mio science planning prediction from the MMO Mission Operation Center, distributed by the [ESA SPICE Service](https://spiftp.esac.esa.int/data/SPICE/BEPICOLOMBO/kernels/spk/) | Numerical trajectory data. Credit JAXA and ESA SPICE Service. Sampled and compressed by `tools/bake/mio_bake.py` as described in `assets/ephem/SOURCES.md` |
| `assets/ephem/{didymos_hera,didymos_bary_hera,dimorphos_hera,hera_didymos,juventas_didymos,milani_didymos}.eph` | [ESA SPICE Service](https://spiftp.esac.esa.int/data/SPICE/HERA/kernels/spk/), Hera mission operations and CubeSat trajectory planning | Numerical states sampled and compressed by `tools/dart/hera_bake.py`. Credit ESA and the Hera, Juventas and Milani teams. See `assets/ephem/SOURCES.md` for prediction and design intervals |
| `assets/ephem/didymos.boulders` | Project simulation based on the [Hera mapping sequence](https://www.esa.int/media/hera-mapping-boulders) (ESA/AFC/Harrison Agrusa) and the ESA Dimorphos ephemeris above | Generated by `tools/dart/boulders.py`. Synthetic states, no ESA images or individual boulder detections included. See `assets/ephem/SOURCES.md` |
| `assets/shapes/{juventas,milani}.mesh` and corresponding PNG atlases | Project models using reference coordinates from [ESA Hera SPICE](https://spiftp.esac.esa.int/data/SPICE/HERA/kernels/) and visual references in the ESA Hera launch kit | Project geometry and materials, GPL-3.0-or-later. No ESA imagery included. See `assets/shapes/SOURCES.md` |
| Other `assets/ephem/*.eph`, `assets/ephem/*.elm` | JPL Horizons (NASA/JPL-Caltech) state vectors (the `.elm` element tables fitted to them by `tools/bake/element_table_bake.py`) | U.S. Government work, public domain |
| Initial states in `assets/scenes/trans_neptunian.toml` | JPL Horizons (NASA/JPL-Caltech) state vectors at one epoch, fetched by `tools/bake/tno_states.py`; the rest of each orbit is integrated at load time | U.S. Government work, public domain |
| `assets/belts/tno_*.bin` | Orbits: JPL Small-Body Database (NASA/JPL-Caltech). Resonance classes: Deep Ecliptic Survey class list by M. W. Buie (Southwest Research Institute), https://www.boulder.swri.edu/~buie/kbo/desclass.html, after Elliot et al. 2005, AJ 129, 1117. Grouped by `tools/belts/make_tno_classes.py` | SBDB: U.S. Government work, public domain. DES classifications: numerical scientific results; credit Elliot et al. 2005 and the Deep Ecliptic Survey Team, as the site asks |
| `assets/ephem/{isee3_geo,isee3_helio,gz}.eph` | Reconstructed from NASA GSFC SSCWeb positions of ISEE-3 and the JPL Navigation ICE trajectory (PDS Small Bodies Node, ICE-C-PLAWAV-3-RDR-ESP-GIACOBIN-ZIN-V1.0) | U.S. Government works / PDS data, public domain |
| `assets/ephem/c67p_spin.toml` | Rotation of comet 67P fitted to ESA's comet attitude kernels (CATT_DV, ESOC Flight Dynamics) from the ESA SPICE Service's Rosetta kernels (https://spiftp.esac.esa.int/data/SPICE/ROSETTA/), processed by `tools/philae/c67p_spin.py` | Public archive data; cite the ESA SPICE Service. See `assets/ephem/SOURCES.md` |
| `assets/ephem/philae_67p.eph` | Philae's descent (SONC-FD, CNES) and bounces (B. Grieger and the 7Dwarfs group, Grieger et al. 2019, Acta Astronautica), from the ESA SPICE Service's Rosetta kernels (https://spiftp.esac.esa.int/data/SPICE/ROSETTA/, also archived in ESA's PSA), processed by `tools/philae/` | Public archive data; cite the ESA SPICE Service, SONC/CNES and Grieger et al. 2019. See `assets/ephem/SOURCES.md` |
| `assets/ephem/tianwen1_mars.eph` | Tianwen-1 orbiter positions from the calibrated MOMAG magnetometer data (Tianwen-1/MOMAG team, University of Science and Technology of China, http://space.ustc.edu.cn/dreams/tw1_momag/) and from the telemetry state vectors decoded by D. Estévez (https://github.com/daniestevez/jupyter_notebooks), propagated by `tools/tianwen1/` with NASA GSFC's GMM-3 Mars gravity field (PDS, public domain) | The MOMAG team asks for an acknowledgement and citations of Wang et al. 2023 (EPP 7, 1), Zou et al. 2023 (Sci. China Tech. Sci. 66, 2396) and Wang et al. 2024 (JGR Space Physics 129, e2023JA031757). See `assets/ephem/SOURCES.md` |
| `assets/ephem/{didymos_bary,dimorphos}.eph` | Dimorphos orbit solution JPL 547 (Naidu & Chesley 2023, figshare, doi:10.6084/m9.figshare.24256069; Naidu et al. 2024, PSJ 5, 74), SPK states converted to ICRF and thinned by `tools/dart/s547_bake.py` | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); credit: S. Naidu & S. Chesley (JPL). Changes: rotated from ecliptic to equatorial axes, knots reduced to 0.5 m. See `assets/ephem/SOURCES.md` |
| `assets/belts/*.bin` | JPL Small-Body Database (NASA/JPL-Caltech) orbital elements | U.S. Government work, public domain |
| `assets/geomag/kp.bin` | Geomagnetic Kp index since 1932, GFZ Helmholtz Centre for Geosciences (Matzka et al. 2021, https://doi.org/10.5880/Kp.0001), converted by `tools/geomag/kp_bake.py` (Kp only) | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); credit: GFZ Helmholtz Centre for Geosciences. Changes: reformatted to one byte per 3-hour interval. See `assets/geomag/SOURCES.md` |
| `src/scene/saturn_aurora.cpp`, Saturn UV overlays | Carbary 2012, doi:10.1029/2012JA017670, equation 2 / table 1; Gerard et al. 2009, doi:10.1029/2008GL036554 | Published numerical facts and independently implemented formulas; project code GPL-3.0-or-later. No paper figures, text or raw UVIS images redistributed. Free Access is not treated as a redistribution license. Sources and assumptions: `assets/geomag/SOURCES.md` |
| `assets/geomag/ganymede_aurora.txt` | Marzok, Schlegel, Saur, Roth, Grodent, Strobel & Retherford (2022), Fig5_BrightnessMap.txt, https://doi.org/10.5281/zenodo.6564687 | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Changes: reformatted, negative background residuals clipped to zero; runtime texture quantization and interpolation. Source paper doi:10.1029/2022JE007256. See `assets/geomag/SOURCES.md` |
| `assets/geomag/uranus_h3p.txt`; the Uranus H3+ profile in `src/scene/aurora_model.cpp`; Uranus's rotation rate | Derived from Melin et al. (2025), https://doi.org/10.5281/zenodo.16085710, and Tiranti (2025), https://doi.org/10.5281/zenodo.17036023, by `tools/geomag/ice_giant_h3p_bake.py` | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). |
| `assets/geomag/neptune_h3p.txt` | Fitted to the figure data of Melin et al. (2025), Nature Astronomy 9, 666 (https://doi.org/10.1038/s41550-025-02507-9), from https://github.com/henrikmelin/neptune-h3p, by `tools/geomag/ice_giant_h3p_bake.py` | Article CC BY 4.0; repository GPL-3.0, compatible with this project. |
| `assets/geomag/neptune_boundaries.txt` | Curves of Figure 4 of Mejnertsen, Eastwood, Chittenden & Masters (2016), *Global MHD simulations of Neptune's magnetosphere*, JGR Space Physics 121, 7497, https://doi.org/10.1002/2015JA022272, read from the article's vector figure by `tools/geomag/neptune_boundaries_fig4.py` | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Changes: the bow shock and magnetopause curves resampled as distance against angle from the Sun's line, smoothed over 2 degrees |
| `assets/geomag/jupiter_oval.txt` | Linus Head, supporting data for Head et al. 2024, A&A 688 A205, https://doi.org/10.5281/zenodo.12067692 | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Changes: System III west longitudes converted to body coordinates; northern and southern reference contours resampled to angular-radius tables. See `assets/geomag/SOURCES.md` |
| `assets/geomag/jupiter_footprints.txt`; satellite lead-angle formulae | Numerical JRM33 + CON2020 mapping computed offline with Matthew Knight James et al.'s JupiterMag 1.5.1; Connerney et al. 2022, https://doi.org/10.1029/2021JE007055; Connerney et al. 2020, https://doi.org/10.1029/2020JA028138; Hue et al. 2023 table 1, https://arxiv.org/html/2304.14949v1 | JupiterMag wheel metadata: GPL-3.0-or-later; its bundled LICENSE: MIT, Copyright (c) 2021 Dr Matt James (retained in `tools/geomag/JupiterMag-LICENSE.txt`). The tool and its DLLs are not distributed with Astraxis. Hue preprint: CC BY 4.0; lead formulae blended locally at the longitude seam. These are computed model outputs, not redistributed UV observations. Parameters, processing and checks: `assets/geomag/SOURCES.md` |
| `assets/stars/hyg.csv` | HYG database v4.4 (astronexus, https://codeberg.org/astronexus/hyg; compiled from Hipparcos, the Yale Bright Star Catalogue and the Gliese Catalogue of Nearby Stars), subset selected by `tools/stars/convert_hyg.py` | CC BY-SA 4.0; credit: astronexus / HYG database. The subset is distributed under the same license |
| `assets/sky/*.jpg` | Model Milky Way maps made by `tools/sky/make_galaxy_sky.py`; the LMC, SMC and M31 in them are cut from `assets/textures/milky_way.jpg` (NASA/GSFC SVS, Deep Star Maps 2020) | Public domain parts credited as for `milky_way.jpg`; the rest is project output (GPL-3.0-or-later) |
| `assets/sky/*_stars.csv` | Statistical stars made by `tools/sky/make_galaxy_sky.py`, with absolute magnitudes and colours drawn from the HYG database v4.4 (astronexus) | CC BY-SA 4.0; credit: astronexus / HYG database |
| `assets/stars/m4.csv` | Gaia DR3 (ESA/Gaia/DPAC), CDS catalogue I/355, members of M4 selected and processed by `tools/stars/make_m4.py` | CC BY-NC 3.0 IGO; credit: ESA/Gaia/DPAC. Non-commercial use only |
| `assets/stars/delta_cep_spips.csv` | SPIPS pulsation model of δ Cephei, Mérand et al. 2015 (A&A 584, A80), CDS catalogue J/A+A/584/A80 (`delcep2.dat`), every 5th phase converted by `tools/cepheid/spips_table.py` | Published research data distributed by the CDS (Strasbourg); credit: Mérand et al. 2015 and the VizieR service. See `assets/stars/SOURCES.md` |
| `assets/stars/polaris_pulsation.csv` | Pulsation cycle of Polaris built by `tools/cepheid/polaris_table.py` from published values: the radial-velocity Fourier coefficients of Anderson 2019 (A&A 623, A146, Table 1), the CHARA mean radius of Evans et al. 2024 (ApJ 971, 190) and the effective temperatures of Usenko et al. 2016 (Odessa Astron. Publ. 29, Table 1) | Derived from published research results; credit: the authors cited. See `assets/stars/SOURCES.md` |
| `assets/textures/jupiter.jpg` | NASA/JPL/Space Science Institute, PIA07782 | Public domain |
| `assets/textures/{eris,haumea,makemake}.jpg` | NASA Visualization Technology Applications and Development (VTAD), NASA Science dwarf-planet 3D models; base colors reprojected by `tools/textures/extract_dwarf_textures.py` | NASA media, generally not subject to U.S. copyright; credit NASA/VTAD. NASA Images and Media Usage Guidelines apply (https://www.nasa.gov/nasa-brand-center/images-and-media/). Illustrative surfaces; source files, hashes and processing in `assets/textures/SOURCES.md` |
| `assets/textures/{uranus,neptune}.jpg` | Hubble Space Telescope OPAL program (PI: A. Simon, GO 13937), archived by STScI/MAST (https://archive.stsci.edu/hlsp/opal, DOI 10.17909/T9G593); zonal profiles and blended maps made by `tools/textures/make_ice_giant_textures.py` | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); credit: NASA, ESA, A.A. Simon, M.H. Wong. Changes: averaged along longitude, filled unobserved latitudes, reprojected |
| `assets/textures/{kerbin,mun,minmus,moho,eve,gilly,duna,ike,dres,jool,laythe,vall,tylo,bop,pol,eeloo}.jpg`, `assets/textures/{kerbin,mun,...,eeloo}_relief.jpg` (all but Jool) | Procedural surfaces and their relief made by `tools/textures/make_kerbol_textures.py`; no game assets | Project output (GPL-3.0-or-later) |
| `assets/scenes/kerbol.toml`, `tools/kerbol/kerbol_bodies.txt` | Orbits, sizes, rotation and atmosphere curves of the stock Kerbol system of Kerbal Space Program 1.12.5, read from the running game with kOS (`tools/kerbol/`) | Numeric facts about the game's world, used for a tribute scene; no game files (textures, models, sky) are included. Kerbal Space Program is a trademark of its owners; Astraxis is not affiliated with or endorsed by them |
| `assets/textures/{io,europa,ganymede,callisto}.jpg` | USGS Astrogeology Science Center, Galileo/Voyager global mosaics | Public domain |
| `assets/textures/{mimas,enceladus,tethys,dione,rhea,iapetus}.jpg` | USGS Astrogeology Science Center / DLR, Cassini ISS (and Voyager) global mosaics | Public domain |
| `assets/textures/{ariel,umbriel,titania,oberon,miranda}.jpg` | USGS Voyager 2 global mosaics, distributed by the JPL Solar System Simulator (Caltech/JPL/USGS) | Public domain (U.S. Government work) |
| `assets/textures/{triton,pluto,charon}.jpg` | USGS Astrogeology Science Center, Voyager 2 (Triton) and New Horizons (Pluto, Charon) global mosaics | Public domain |
| `assets/textures/{mercury,mars,vesta,ceres}.jpg` | USGS Astrogeology Science Center (Vesta, Ceres with DLR), MESSENGER, Viking and Dawn global mosaics | Public domain |
| `assets/textures/venus.jpg` | USGS Astrogeology Science Center, Venus Magellan Global C3-MDIR Synthetic Color Mosaic 4641m | Public domain |
| `assets/textures/titan.jpg` | USGS Astrogeology Science Center / Cassini ISS Team, Titan Cassini ISS Global Mosaic 4005m | Public domain; please cite the authors |
| `assets/ephem/proteus_nep.elm` | JPL NEP098, Brozović & Jacobson 2026; Proteus (808) relative to Neptune (899), 1972-2100 | JPL/NAIF scientific ephemeris data; source and fitting procedure in `assets/ephem/SOURCES.md` |
| `assets/shapes/proteus.mesh` | Philip Stooke, Stooke small bodies shape models V1.0 (NASA PDS, 2025), doi:10.26033/yt84-5y91; Stooke 1994, EMP 65, 31-54; Voyager 2 ISSN | Public domain (PDS data); supplied OBJ verified against `n8proteus.tab`; processing and hashes in `assets/shapes/SOURCES.md` |
| `assets/shapes/larissa.mesh` | Philip Stooke, Stooke small bodies shape models V1.0 (NASA PDS, 2025), doi:10.26033/yt84-5y91. Stooke 1994, EMP 65, 31-54. | Public domain (PDS data). OBJ conversion and hashes in `assets/shapes/SOURCES.md`. |
| `assets/shapes/{amalthea,thebe}.mesh` | P. Stooke, Stooke Small Body Shape Models V2.0 (PDS Small Bodies Node) | Public domain (PDS data) |
| `assets/textures/amalthea.jpg` | P. Stooke, Stooke Small Bodies Maps V3.0 (PDS Small Bodies Node), Amalthea shaded relief | Public domain; credit: Stooke, P., Stooke Small Bodies Maps V3.0, NASA PDS, 2015 |
| `assets/shapes/{67p,steins,lutetia}.mesh` | ESA Rosetta OSIRIS shape models (PDS Small Bodies Node: RO-C-MULTI-5-67P-SHAPE-V2.0, SHAP5, Gaskell & Jorda; RO-A-OSINAC_OSIWAC-5-STEINS-SHAPE-V1.0, Jorda et al. 2012; RO-A-OSINAC_OSIWAC-5-LUTETIA-SHAPE-V1.0, Sierks et al. 2011) | PDS archive data; cite the datasets and authors |
| `assets/shapes/{hyperion,janus,epimetheus,prometheus,pandora,pan,daphnis,telesto,calypso,helene}.mesh` | P. C. Thomas, Saturn Small Moon Shape Models V1.0 (PDS Small Bodies Node, Cassini ISS) | Public domain (PDS data) |
| `assets/shapes/phoebe.mesh` | R. W. Gaskell, Gaskell Phoebe Shape Model V1.0 (PDS Small Bodies Node, Cassini ISS; doi:10.26033/ehkj-xj95) | Public domain (PDS data) |
| `assets/shapes/pallas.mesh` | “(2) Pallas - MPCD model” by marin (@marin14) on Sketchfab (https://sketchfab.com/3d-models/2-pallas-mpcd-model-59c1ec418b2f4f13bc182633a2cddc66), from the VLT/SPHERE large programme (Marsset et al. 2020; Vernazza et al. 2021); converted to the AXMESH2 format | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) |
| `assets/stars/eta_car_aavso.csv` | AAVSO International Database (https://www.aavso.org), visual and V observations of eta Carinae, binned by `tools/eta_car/aavso_light_curve.js`; before 1916 the historical estimates of Frew 2004 (Journal of Astronomical Data 10, 6) and Smith & Frew 2011 (MNRAS 415, 2009) | Free to use with acknowledgment (AAVSO Data Usage Guidelines): "We acknowledge with thanks the variable star observations from the AAVSO International Database contributed by observers worldwide and used in this research." |
| `assets/shapes/homunculus.mesh` | ESO, “A 3D Model of the Homunculus Nebula around the star Eta Carinae” (3dmodel_004, https://www.eso.org/public/products/models3d/3dmodel_004/), the SHAPE model of Steffen et al. 2014 (MNRAS 442, 3316); credit: NASA's Goddard Space Flight Center/Ed Campion & UNAM/W. Steffen; converted to the AXMESH2 format | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/), per ESO's usage terms |
| `assets/shapes/{voyager,jwst,parker,new_horizons,cassini,juno,galileo,pioneer10,hubble,chandra,roman,spitzer,kepler,tess,wmap,maven,mro,odyssey,messenger,ladee,themis,rosetta,tgo,clipper,dart,isee3}.mesh` and the texture atlases of the same names in `assets/textures/` | NASA 3D Resources (https://github.com/nasa/NASA-3D-Resources): Voyager Probe (B), NASA/Michael D. Carbajal; James Webb Space Telescope (B), NASA/Christopher R. Meaney; Parker Solar Probe, NASA/Matthew J. Garcia; Cassini-Huygens (A), Cassini without Huygens, NASA/Brian E. Kumanchik; Juno (A), no author named on its page; Galileo, NASA/JPL/Solar System Simulator; Pioneer 10, Mars Odyssey and THEMIS, NASA/JPL/Eyes on the Solar System; Chandra X-ray Observatory and MAVEN (B), NASA/Brian E. Kumanchik; Kepler (A) and MRO (C), NASA/Brian E. Kumanchik and NASA/Christian A. Lopez; Spitzer Space Telescope, NASA/Janice C. Lee and NASA/Robert L. Hurt; TESS (A), WMAP and LADEE, NASA/Christopher R. Meaney; Roman (B), MESSENGER, Rosetta and Double Asteroid Redirection Test (DART), no author named on their pages; International Sun-Earth Explorer-3 (https://science.nasa.gov/3d-resources/international-sun-earth-explorer-3/, printable parts, assembled by the tool), no author named. New Horizons 3D Model (https://science.nasa.gov/resource/new-horizons-3d-model/) Hubble Space Telescope 3D Model (https://science.nasa.gov/resource/hubble-space-telescope-3d-model-2/), Trace Gas Orbiter 3D Model (https://science.nasa.gov/resource/trace-gas-orbiter-3d-model/) and Europa Clipper 3D Model (https://science.nasa.gov/resource/europa-clipper-3d-model/), NASA Visualization Technology Applications and Development. Converted by `tools/shapes/make_spacecraft.py`; the NASA and ESA logotypes and the HEND emblem in the Voyager, Hubble and Odyssey textures are painted over | NASA media: generally not subject to copyright in the United States, per the NASA Images and Media Usage Guidelines; NASA's insignia and logotypes excepted; no NASA endorsement implied |
| `assets/shapes/{bepi_mcs,giotto,herschel,huygens,juice,mars_express,philae,planck,solar_orbiter,venus_express,bepi_mpo,bepi_mio}.mesh`, `assets/textures/bepi_mcs.png` and `assets/textures/{giotto,herschel,huygens,juice,mars_express,philae,planck,solar_orbiter,venus_express}.jpg` | European Space Agency (ESA), [ESA SciFleet](https://scifleet.esa.int/model-downloads).  | [CC BY](https://creativecommons.org/cc-licenses/) |
| `assets/shapes/{gaia,euclid}.mesh` and the texture atlases of the same names in `assets/textures/` | Gaia Sky's spacecraft repository (https://gaia.ari.uni-heidelberg.de/gaiasky/repository/extra/spacecraft/): Gaia 3D model by Toni Sagrista; Euclid 3D model by ESA (https://scifleet.esa.int/model/euclid), as redistributed by Gaia Sky. Converted by `tools/shapes/make_spacecraft.py` | [CC BY](https://creativecommons.org/cc-licenses/) |
| `assets/shapes/vesta.mesh` | USGS Astrogeology Science Center / DLR, Vesta Dawn FC HAMO global DTM | Public domain |
| `assets/textures/{phobos,deimos}.jpg`, `assets/shapes/{phobos,deimos}.mesh` | P. C. Thomas, Phobos and Deimos image mosaics and shape models, PDS Small Bodies Node “Small Body Optical Shape Models” (ast-sat.thomas.shape-models V1.0) | Public domain (PDS data) |
| `assets/shapes/{didymos,dimorphos}.mesh` | DART Shapemodel Archive Bundle (Daly, Barnouin, Ernst, Nair, Espiritu, Waller; PDS Small Bodies Node, doi:10.26007/96fn-p578): Didymos v003, Dimorphos v004 | Public domain (PDS data); cite the dataset and authors |
| `assets/shapes/arrokoth.mesh` | NASA New Horizons project, Porter et al. 2024 Arrokoth shape model (PDS Small Bodies Node, doi:10.26007/97r3-1e19) | Public domain (PDS data) |
| `assets/rings/saturn_rss.ring` | NASA PDS Ring-Moon Systems Node, Cassini Radio Science ring occultation (CORSS_8001, Marouf et al.) | Public domain |
| `assets/textures/earth.jpg` | NASA Earth Observatory, Blue Marble Next Generation (Reto Stöckli) | Public domain; credit: NASA Earth Observatory |
| `assets/textures/earth_clouds.jpg` | NASA Earth Observatory, Blue Marble (2002) cloud layer `cloud_combined_2048.jpg` (image by Reto Stöckli, NASA Goddard Space Flight Center), converted to one channel by `tools/textures/prepare_textures.py` | Public domain; credit: NASA Earth Observatory |
| `assets/textures/earth_night.jpg` | NASA Earth Observatory, Earth at Night (Black Marble) 2016 grayscale map (Suomi NPP VIIRS), downscaled by `tools/textures/prepare_textures.py` | Public domain; credit: NASA Earth Observatory |
| `assets/textures/moon_relief.jpg` | LRO LOLA gridded topography `LDEM_16` (Smith et al. 2010), NASA PDS Geosciences Node; slopes baked by `tools/textures/make_relief.py` | Public domain (PDS data); cite the LOLA team |
| `assets/textures/mars_relief.jpg` | MGS MOLA Mission Experiment Gridded Data Record `megt90n000eb` (Smith et al. 2001), NASA PDS Geosciences Node; slopes baked by `tools/textures/make_relief.py` | Public domain (PDS data); cite the MOLA team |
| `assets/textures/earth_relief.jpg` | NOAA National Geophysical Data Center, ETOPO5 5-minute gridded elevations (1988); Natural Earth 1:50m land, lakes and Antarctic ice shelves (naturalearthdata.com); baked by `tools/textures/make_relief.py` | Public domain (U.S. Government work; Natural Earth is public domain) |
| `assets/textures/moon.jpg` | NASA's Scientific Visualization Studio, CGI Moon Kit (LRO data) | Public domain; credit: NASA's Scientific Visualization Studio |
| `assets/fonts/Jost-{300-Light,400-Book}.ttf` | Jost* 3.5 by indestructible type* (Owen Earl), <https://github.com/indestructible-type/Jost>, unmodified | SIL Open Font License 1.1; full text in `assets/fonts/OFL.txt` |
| `assets/fonts/DidactGothic-Regular.ttf` | Didact Gothic by Daniel Johnson, from Google Fonts (<https://github.com/google/fonts/tree/main/ofl/didactgothic>), unmodified; only its Greek letters are used | SIL Open Font License 1.1; full text in `assets/fonts/DidactGothic-OFL.txt` |
| `assets/scenes/alpha_centauri.toml` (orbit of α Cen Ab) | One orbit (line 457077) of “S1+C1_stable_orbits_consistent_with_JWST_nondetections.txt”, Beichman, Sanghi et al. 2025, Zenodo record 16280658 (doi:10.5281/zenodo.16280658), converted to the scene's elements | CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/); credit: Beichman & Sanghi et al. 2025 |
| `assets/textures/milky_way.jpg` | NASA/GSFC Scientific Visualization Studio, Deep Star Maps 2020 | Public domain; credit: NASA/Goddard Space Flight Center Scientific Visualization Studio. Gaia DR2: ESA/Gaia/DPAC |

---

## License texts

### SDL3

```text
Copyright (C) 1997-2026 Sam Lantinga <slouken@libsdl.org>

This software is provided 'as-is', without any express or implied
warranty.  In no event will the authors be held liable for any damages
arising from the use of this software.

Permission is granted to anyone to use this software for any purpose,
including commercial applications, and to alter it and redistribute it
freely, subject to the following restrictions:

1. The origin of this software must not be misrepresented; you must not
   claim that you wrote the original software. If you use this software
   in a product, an acknowledgment in the product documentation would be
   appreciated but is not required.
2. Altered source versions must be plainly marked as such, and must not be
   misrepresented as being the original software.
3. This notice may not be removed or altered from any source distribution.


```

### GLM

```text
================================================================================
OpenGL Mathematics (GLM)
--------------------------------------------------------------------------------
GLM is licensed under The Happy Bunny License or MIT License

================================================================================
The Happy Bunny License (Modified MIT License)
--------------------------------------------------------------------------------
Copyright (c) 2005 - G-Truc Creation

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

Restrictions:
 By making use of the Software for military purposes, you choose to make a
 Bunny unhappy.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.

================================================================================
The MIT License
--------------------------------------------------------------------------------
Copyright (c) 2005 - G-Truc Creation

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.

```

### Dear ImGui

```text
The MIT License (MIT)

Copyright (c) 2014-2026 Omar Cornut

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

```

### ProggyClean / ProggyForever fonts

```text
ProggyClean.ttf: MIT License / Copyright (c) 2004, 2005 Tristan Grimmer
ProggyForever: MIT License / Copyright (c) 2026 Disco Hello, Copyright (c) 2019,2023 Tristan Grimmer

The MIT License text is the same as for Dear ImGui above, with the copyright
notices replaced by those listed here.
```

### Jost* font

```text
Copyright 2019 indestructible type* (https://github.com/indestructible-type)

This Font Software is licensed under the SIL Open Font License, Version 1.1.
The full license text is in assets/fonts/OFL.txt, distributed with the font.
```

### Didact Gothic font

```text
Copyright (c) 2009, 2010, 2011 Daniel Johnson (<il.basso.buffo@gmail.com>).
Copyright 2016 The Didact Gothic Project Authors (il.basso.buffo@gmail.com)

This Font Software is licensed under the SIL Open Font License, Version 1.1.
The full license text is in assets/fonts/DidactGothic-OFL.txt, distributed with the font.
```

### toml++

```text
MIT License

Copyright (c) Mark Gillard <mark.gillard@outlook.com.au>

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated
documentation files (the "Software"), to deal in the Software without restriction, including without limitation the
rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the
Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE
WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

```

### stb_image

```text
This software is available under 2 licenses -- choose whichever you prefer.
------------------------------------------------------------------------------
ALTERNATIVE A - MIT License
Copyright (c) 2017 Sean Barrett
Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the "Software"), to deal in
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to do
so, subject to the following conditions:
The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
------------------------------------------------------------------------------
ALTERNATIVE B - Public Domain (www.unlicense.org)
This is free and unencumbered software released into the public domain.
Anyone is free to copy, modify, publish, use, compile, sell, or distribute this
software, either in source code form or as a compiled binary, for any purpose,
commercial or non-commercial, and by any means.
In jurisdictions that recognize copyright laws, the author or authors of this
software dedicate any and all copyright interest in the software to the public
domain. We make this dedication for the benefit of the public at large and to
the detriment of our heirs and successors. We intend this dedication to be an
overt act of relinquishment in perpetuity of all present and future rights to
this software under copyright law.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN
ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

```

### Orbit-Simulate-Part-For-Toward-Astral-Harbor (Apache-2.0)

```text
                                 Apache License
                           Version 2.0, January 2004
                        http://www.apache.org/licenses/

   TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION

   1. Definitions.

      "License" shall mean the terms and conditions for use, reproduction,
      and distribution as defined by Sections 1 through 9 of this document.

      "Licensor" shall mean the copyright owner or entity authorized by
      the copyright owner that is granting the License.

      "Legal Entity" shall mean the union of the acting entity and all
      other entities that control, are controlled by, or are under common
      control with that entity. For the purposes of this definition,
      "control" means (i) the power, direct or indirect, to cause the
      direction or management of such entity, whether by contract or
      otherwise, or (ii) ownership of fifty percent (50%) or more of the
      outstanding shares, or (iii) beneficial ownership of such entity.

      "You" (or "Your") shall mean an individual or Legal Entity
      exercising permissions granted by this License.

      "Source" form shall mean the preferred form for making modifications,
      including but not limited to software source code, documentation
      source, and configuration files.

      "Object" form shall mean any form resulting from mechanical
      transformation or translation of a Source form, including but
      not limited to compiled object code, generated documentation,
      and conversions to other media types.

      "Work" shall mean the work of authorship, whether in Source or
      Object form, made available under the License, as indicated by a
      copyright notice that is included in or attached to the work
      (an example is provided in the Appendix below).

      "Derivative Works" shall mean any work, whether in Source or Object
      form, that is based on (or derived from) the Work and for which the
      editorial revisions, annotations, elaborations, or other modifications
      represent, as a whole, an original work of authorship. For the purposes
      of this License, Derivative Works shall not include works that remain
      separable from, or merely link (or bind by name) to the interfaces of,
      the Work and Derivative Works thereof.

      "Contribution" shall mean any work of authorship, including
      the original version of the Work and any modifications or additions
      to that Work or Derivative Works thereof, that is intentionally
      submitted to Licensor for inclusion in the Work by the copyright owner
      or by an individual or Legal Entity authorized to submit on behalf of
      the copyright owner. For the purposes of this definition, "submitted"
      means any form of electronic, verbal, or written communication sent
      to the Licensor or its representatives, including but not limited to
      communication on electronic mailing lists, source code control systems,
      and issue tracking systems that are managed by, or on behalf of, the
      Licensor for the purpose of discussing and improving the Work, but
      excluding communication that is conspicuously marked or otherwise
      designated in writing by the copyright owner as "Not a Contribution."

      "Contributor" shall mean Licensor and any individual or Legal Entity
      on behalf of whom a Contribution has been received by Licensor and
      subsequently incorporated within the Work.

   2. Grant of Copyright License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      copyright license to reproduce, prepare Derivative Works of,
      publicly display, publicly perform, sublicense, and distribute the
      Work and such Derivative Works in Source or Object form.

   3. Grant of Patent License. Subject to the terms and conditions of
      this License, each Contributor hereby grants to You a perpetual,
      worldwide, non-exclusive, no-charge, royalty-free, irrevocable
      (except as stated in this section) patent license to make, have made,
      use, offer to sell, sell, import, and otherwise transfer the Work,
      where such license applies only to those patent claims licensable
      by such Contributor that are necessarily infringed by their
      Contribution(s) alone or by combination of their Contribution(s)
      with the Work to which such Contribution(s) was submitted. If You
      institute patent litigation against any entity (including a
      cross-claim or counterclaim in a lawsuit) alleging that the Work
      or a Contribution incorporated within the Work constitutes direct
      or contributory patent infringement, then any patent licenses
      granted to You under this License for that Work shall terminate
      as of the date such litigation is filed.

   4. Redistribution. You may reproduce and distribute copies of the
      Work or Derivative Works thereof in any medium, with or without
      modifications, and in Source or Object form, provided that You
      meet the following conditions:

      (a) You must give any other recipients of the Work or
          Derivative Works a copy of this License; and

      (b) You must cause any modified files to carry prominent notices
          stating that You changed the files; and

      (c) You must retain, in the Source form of any Derivative Works
          that You distribute, all copyright, patent, trademark, and
          attribution notices from the Source form of the Work,
          excluding those notices that do not pertain to any part of
          the Derivative Works; and

      (d) If the Work includes a "NOTICE" text file as part of its
          distribution, then any Derivative Works that You distribute must
          include a readable copy of the attribution notices contained
          within such NOTICE file, excluding those notices that do not
          pertain to any part of the Derivative Works, in at least one
          of the following places: within a NOTICE text file distributed
          as part of the Derivative Works; within the Source form or
          documentation, if provided along with the Derivative Works; or,
          within a display generated by the Derivative Works, if and
          wherever such third-party notices normally appear. The contents
          of the NOTICE file are for informational purposes only and
          do not modify the License. You may add Your own attribution
          notices within Derivative Works that You distribute, alongside
          or as an addendum to the NOTICE text from the Work, provided
          that such additional attribution notices cannot be construed
          as modifying the License.

      You may add Your own copyright statement to Your modifications and
      may provide additional or different license terms and conditions
      for use, reproduction, or distribution of Your modifications, or
      for any such Derivative Works as a whole, provided Your use,
      reproduction, and distribution of the Work otherwise complies with
      the conditions stated in this License.

   5. Submission of Contributions. Unless You explicitly state otherwise,
      any Contribution intentionally submitted for inclusion in the Work
      by You to the Licensor shall be under the terms and conditions of
      this License, without any additional terms or conditions.
      Notwithstanding the above, nothing herein shall supersede or modify
      the terms of any separate license agreement you may have executed
      with Licensor regarding such Contributions.

   6. Trademarks. This License does not grant permission to use the trade
      names, trademarks, service marks, or product names of the Licensor,
      except as required for reasonable and customary use in describing the
      origin of the Work and reproducing the content of the NOTICE file.

   7. Disclaimer of Warranty. Unless required by applicable law or
      agreed to in writing, Licensor provides the Work (and each
      Contributor provides its Contributions) on an "AS IS" BASIS,
      WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
      implied, including, without limitation, any warranties or conditions
      of TITLE, NON-INFRINGEMENT, MERCHANTABILITY, or FITNESS FOR A
      PARTICULAR PURPOSE. You are solely responsible for determining the
      appropriateness of using or redistributing the Work and assume any
      risks associated with Your exercise of permissions under this License.

   8. Limitation of Liability. In no event and under no legal theory,
      whether in tort (including negligence), contract, or otherwise,
      unless required by applicable law (such as deliberate and grossly
      negligent acts) or agreed to in writing, shall any Contributor be
      liable to You for damages, including any direct, indirect, special,
      incidental, or consequential damages of any character arising as a
      result of this License or out of the use or inability to use the
      Work (including but not limited to damages for loss of goodwill,
      work stoppage, computer failure or malfunction, or any and all
      other commercial damages or losses), even if such Contributor
      has been advised of the possibility of such damages.

   9. Accepting Warranty or Additional Liability. While redistributing
      the Work or Derivative Works thereof, You may choose to offer,
      and charge a fee for, acceptance of support, warranty, indemnity,
      or other liability obligations and/or rights consistent with this
      License. However, in accepting such obligations, You may act only
      on Your own behalf and on Your sole responsibility, not on behalf
      of any other Contributor, and only if You agree to indemnify,
      defend, and hold each Contributor harmless for any liability
      incurred by, or claims asserted against, such Contributor by reason
      of your accepting any such warranty or additional liability.

   END OF TERMS AND CONDITIONS

   APPENDIX: How to apply the Apache License to your work.

      To apply the Apache License to your work, attach the following
      boilerplate notice, with the fields enclosed by brackets "[]"
      replaced with your own identifying information. (Don't include
      the brackets!)  The text should be enclosed in the appropriate
      comment syntax for the file format. We also recommend that a
      file or class name and description of purpose be included on the
      same "printed page" as the copyright notice for easier
      identification within third-party archives.

   Copyright [yyyy] [name of copyright owner]

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

```

## VC-LTL5 license

VC-LTL5 is used unmodified in Windows CI builds. Its corresponding source is available at <https://github.com/Chuyu-Team/VC-LTL5/tree/v5.3.1>.

```text
Eclipse Public License - v 2.0

THE ACCOMPANYING PROGRAM IS PROVIDED UNDER THE TERMS OF THIS ECLIPSE PUBLIC LICENSE ("AGREEMENT"). ANY USE, REPRODUCTION OR DISTRIBUTION OF THE PROGRAM CONSTITUTES RECIPIENT'S ACCEPTANCE OF THIS AGREEMENT.

1. DEFINITIONS

"Contribution" means:

a) in the case of the initial Contributor, the initial content Distributed under this Agreement, and

b) in the case of each subsequent Contributor: i) changes to the Program, and ii) additions to the Program; where such changes and/or additions to the Program originate from and are Distributed by that particular Contributor. A Contribution "originates" from a Contributor if it was added to the Program by such Contributor itself or anyone acting on such Contributor's behalf. Contributions do not include changes or additions to the Program that are not Modified Works.

"Contributor" means any person or entity that Distributes the Program.

"Licensed Patents" mean patent claims licensable by a Contributor which are necessarily infringed by the use or sale of its Contribution alone or when combined with the Program.

"Program" means the Contributions Distributed in accordance with this Agreement.

"Recipient" means anyone who receives the Program under this Agreement or any Secondary License (as applicable), including Contributors.

"Derivative Works" shall mean any work, whether in Source Code or other form, that is based on (or derived from) the Program and for which the editorial revisions, annotations, elaborations, or other modifications represent, as a whole, an original work of authorship.

"Modified Works" shall mean any work in Source Code or other form that results from an addition to, deletion from, or modification of the contents of the Program, including, for purposes of clarity any new file in Source Code form that contains any contents of the Program. Modified Works shall not include works that contain only declarations, interfaces, types, classes, structures, or files of the Program solely in each case in order to link to, bind by name, or subclass the Program or Modified Works thereof.

"Distribute" means the acts of a) distributing or b) making available in any manner that enables the transfer of a copy.

"Source Code" means the form of a Program preferred for making modifications, including but not limited to software source code, documentation source, and configuration files.

"Secondary License" means either the GNU General Public License, Version 2.0, or any later versions of that license, including any exceptions or additional permissions as identified by the initial Contributor.

2. GRANT OF RIGHTS

a) Subject to the terms of this Agreement, each Contributor hereby grants Recipient a non-exclusive, worldwide, royalty-free copyright license to reproduce, prepare Derivative Works of, publicly display, publicly perform, Distribute and sublicense the Contribution of such Contributor, if any, and such Derivative Works.

b) Subject to the terms of this Agreement, each Contributor hereby grants Recipient a non-exclusive, worldwide, royalty-free patent license under Licensed Patents to make, use, sell, offer to sell, import and otherwise transfer the Contribution of such Contributor, if any, in Source Code or other form. This patent license shall apply to the combination of the Contribution and the Program if, at the time the Contribution is added by the Contributor, such addition of the Contribution causes such combination to be covered by the Licensed Patents. The patent license shall not apply to any other combinations which include the Contribution. No hardware per se is licensed hereunder.

c) Recipient understands that although each Contributor grants the licenses to its Contributions set forth herein, no assurances are provided by any Contributor that the Program does not infringe the patent or other intellectual property rights of any other entity. Each Contributor disclaims any liability to Recipient for claims brought by any other entity based on infringement of intellectual property rights or otherwise. As a condition to exercising the rights and licenses granted hereunder, each Recipient hereby assumes sole responsibility to secure any other intellectual property rights needed, if any. For example, if a third party patent license is required to allow Recipient to Distribute the Program, it is Recipient's responsibility to acquire that license before distributing the Program.

d) Each Contributor represents that to its knowledge it has sufficient copyright rights in its Contribution, if any, to grant the copyright license set forth in this Agreement.

e) Notwithstanding the terms of any Secondary License, no Contributor makes additional grants to any Recipient (other than those set forth in this Agreement) as a result of such Recipient's receipt of the Program under the terms of a Secondary License (if permitted under the terms of Section 3).

3. REQUIREMENTS

3.1 If a Contributor Distributes the Program in any form, then:

a) the Program must also be made available as Source Code, in accordance with section 3.2, and the Contributor must accompany the Program with a statement that the Source Code for the Program is available under this Agreement, and informs Recipients how to obtain it in a reasonable manner on or through a medium customarily used for software exchange; and

b) the Contributor may Distribute the Program under a license different than this Agreement, provided that such license: i) effectively disclaims on behalf of all other Contributors all warranties and conditions, express and implied, including warranties or conditions of title and non-infringement, and implied warranties or conditions of merchantability and fitness for a particular purpose;

ii) effectively excludes on behalf of all other Contributors all liability for damages, including direct, indirect, special, incidental and consequential damages, such as lost profits;

iii) does not attempt to limit or alter the recipients' rights in the Source Code under section 3.2; and

iv) requires any subsequent distribution of the Program by any party to be under a license that satisfies the requirements of this section 3.

3.2 When the Program is Distributed as Source Code:

a) it must be made available under this Agreement, or if the Program (i) is combined with other material in a separate file or files made available under a Secondary License, and (ii) the initial Contributor attached to the Source Code the notice described in Exhibit A of this Agreement, then the Program may be made available under the terms of such Secondary Licenses, and

b) a copy of this Agreement must be included with each copy of the Program.

3.3 Contributors may not remove or alter any copyright, patent, trademark, attribution notices, disclaimers of warranty, or limitations of liability ("notices") contained within the Program from any copy of the Program which they Distribute, provided that Contributors may add their own appropriate notices.

4. COMMERCIAL DISTRIBUTION

Commercial distributors of software may accept certain responsibilities with respect to end users, business partners and the like. While this license is intended to facilitate the commercial use of the Program, the Contributor who includes the Program in a commercial product offering should do so in a manner which does not create potential liability for other Contributors. Therefore, if a Contributor includes the Program in a commercial product offering, such Contributor ("Commercial Contributor") hereby agrees to defend and indemnify every other Contributor ("Indemnified Contributor") against any losses, damages and costs (collectively "Losses") arising from claims, lawsuits and other legal actions brought by a third party against the Indemnified Contributor to the extent caused by the acts or omissions of such Commercial Contributor in connection with its distribution of the Program in a commercial product offering. The obligations in this section do not apply to any claims or Losses relating to any actual or alleged intellectual property infringement. In order to qualify, an Indemnified Contributor must: a) promptly notify the Commercial Contributor in writing of such claim, and b) allow the Commercial Contributor to control, and cooperate with the Commercial Contributor in, the defense and any related settlement negotiations. The Indemnified Contributor may participate in any such claim at its own expense.

For example, a Contributor might include the Program in a commercial product offering, Product X. That Contributor is then a Commercial Contributor. If that Commercial Contributor then makes performance claims, or offers warranties related to Product X, those performance claims and warranties are such Commercial Contributor's responsibility alone. Under this section, the Commercial Contributor would have to defend claims against the other Contributors related to those performance claims and warranties, and if a court requires any other Contributor to pay any damages as a result, the Commercial Contributor must pay those damages.

5. NO WARRANTY

EXCEPT AS EXPRESSLY SET FORTH IN THIS AGREEMENT, AND TO THE EXTENT PERMITTED BY APPLICABLE LAW, THE PROGRAM IS PROVIDED ON AN "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, EITHER EXPRESS OR IMPLIED INCLUDING, WITHOUT LIMITATION, ANY WARRANTIES OR CONDITIONS OF TITLE, NON-INFRINGEMENT, MERCHANTABILITY OR FITNESS FOR A PARTICULAR PURPOSE. Each Recipient is solely responsible for determining the appropriateness of using and distributing the Program and assumes all risks associated with its exercise of rights under this Agreement, including but not limited to the risks and costs of program errors, compliance with applicable laws, damage to or loss of data, programs or equipment, and unavailability or interruption of operations.

6. DISCLAIMER OF LIABILITY

EXCEPT AS EXPRESSLY SET FORTH IN THIS AGREEMENT, AND TO THE EXTENT PERMITTED BY APPLICABLE LAW, NEITHER RECIPIENT NOR ANY CONTRIBUTORS SHALL HAVE ANY LIABILITY FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING WITHOUT LIMITATION LOST PROFITS), HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OR DISTRIBUTION OF THE PROGRAM OR THE EXERCISE OF ANY RIGHTS GRANTED HEREUNDER, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGES.

7. GENERAL

If any provision of this Agreement is invalid or unenforceable under applicable law, it shall not affect the validity or enforceability of the remainder of the terms of this Agreement, and without further action by the parties hereto, such provision shall be reformed to the minimum extent necessary to make such provision valid and enforceable.

If Recipient institutes patent litigation against any entity (including a cross-claim or counterclaim in a lawsuit) alleging that the Program itself (excluding combinations of the Program with other software or hardware) infringes such Recipient's patent(s), then such Recipient's rights granted under Section 2(b) shall terminate as of the date such litigation is filed.

All Recipient's rights under this Agreement shall terminate if it fails to comply with any of the material terms or conditions of this Agreement and does not cure such failure in a reasonable period of time after becoming aware of such noncompliance. If all Recipient's rights under this Agreement terminate, Recipient agrees to cease use and distribution of the Program as soon as reasonably practicable. However, Recipient's obligations under this Agreement and any licenses granted by Recipient relating to the Program shall continue and survive.

Everyone is permitted to copy and distribute copies of this Agreement, but in order to avoid inconsistency the Agreement is copyrighted and may only be modified in the following manner. The Agreement Steward reserves the right to publish new versions (including revisions) of this Agreement from time to time. No one other than the Agreement Steward has the right to modify this Agreement. The Eclipse Foundation is the initial Agreement Steward. The Eclipse Foundation may assign the responsibility to serve as the Agreement Steward to a suitable separate entity. Each new version of the Agreement will be given a distinguishing version number. The Program (including Contributions) may always be Distributed subject to the version of the Agreement under which it was received. In addition, after a new version of the Agreement is published, Contributor may elect to Distribute the Program (including its Contributions) under the new version.

Except as expressly stated in Sections 2(a) and 2(b) above, Recipient receives no rights or licenses to the intellectual property of any Contributor under this Agreement, whether expressly, by implication, estoppel or otherwise. All rights in the Program not expressly granted under this Agreement are reserved. Nothing in this Agreement is intended to be enforceable by any entity that is not a Contributor or Recipient. No third-party beneficiary rights are created under this Agreement.

Exhibit A - Form of Secondary Licenses Notice

"This Source Code may also be made available under the following Secondary Licenses when the conditions for such availability set forth in the Eclipse Public License, v. 2.0 are satisfied: {name license(s), version(s), and exceptions or additional permissions here}."

Simply including a copy of this Agreement, including this Exhibit A is not sufficient to license the Source Code under Secondary Licenses.

If it is not possible or desirable to put the notice in a particular file, then You may include the notice in a location (such as a LICENSE file in a relevant directory) where a recipient would be likely to look for such a notice.

You may add additional accurate notices of copyright ownership.

```

### Europa optical aurora measurements

The Europa model uses factual line-brightness measurements from de Kleer et al. (2023), *The Optical Aurorae of Europa, Ganymede, and Callisto*, PSJ 4, 37, doi:10.3847/PSJ/acb53c, Table 2 ([arXiv](https://arxiv.org/abs/2302.08487)). The smooth spatial model is an original approximation informed by de Kleer & Brown (2018), [Europa’s Optical Aurora](https://arxiv.org/abs/1809.04617). No paper images or maps are redistributed. Parameters, color conversion and limitations are recorded in `assets/geomag/SOURCES.md`; no public-domain claim is made for the papers.

### Io and Callisto optical aurora measurements and colors

The Io model uses the eight detected optical lines from the 2023-08-09 column of Table 2 in Milby, de Kleer & Schmidt (2025), *Detection of New Auroral Emissions at Io and Implications for Its Interaction with the Plasma Torus*, doi:10.3847/PSJ/ade0b1 ([arXiv](https://arxiv.org/abs/2508.04807)). Callisto uses the 2021-07-04 red doublet measurements in de Kleer et al. (2023), doi:10.3847/PSJ/acb53c ([arXiv](https://arxiv.org/abs/2302.08487)). The models use factual measurements with original approximate spatial profiles; no paper images are redistributed.

The new line-color coefficients were calculated with `aurora_colors.py` using CIE 1931 2-degree matching functions distributed by Colour, revision `9072a98d04e048fe0ea2b1e3aa8429d6e95d37b6`. Copyright 2013 Colour Developers, BSD-3-Clause; the full notice is in [Colour-LICENSE.txt](tools/geomag/Colour-LICENSE.txt). The matching-function table and Colour implementation are not runtime dependencies. Processing and model limitations are recorded in `assets/geomag/SOURCES.md`.

### M87 optical jet measurements

The M87 scene uses measured knot positions and proper motions from [Meyer et al. (2013), Table 1 and Fig. 3](https://doi.org/10.1088/2041-8205/774/2/L21). The HST-1 light curve combines Hubble F606W measurements from Perlman et al. (2001, 2011) and the EHT MWL Science Working Group (2021). The scene and light curve contain numerical measurements and original spatial profiles. The data sources and magnitude conversion are listed in [the photometry notes](assets/stars/SOURCES.md#m87-喷流结点-hst-1).
