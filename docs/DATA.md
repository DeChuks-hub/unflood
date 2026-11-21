# Data

Rules:
- **Never commit data.** Everything lives under `D:\ambaliya-data` (the env var `AMBALIYA_DATA` overrides it).
- **Ask the user before every download**, and give the file, the source and the size.
- **The user creates accounts** and writes credential files; never ask for keys in chat.
- **Check each licence** before use, and cite every source in the README and the report.

## Layout

    D:\ambaliya-data\
      raw\          downloads exactly as received (never edited); raw\downloads.json logs URL, size, SHA-256
      processed\    clipped, reprojected, gridded inputs (made by scripts; safe to delete and rebuild)
      runs\         one folder per run: manifest.json, checkpoint, depth maps, h_max

## Sources used

| Data | Use | Source | Access | Licence |
|---|---|---|---|---|
| FABDEM v1-2 (30 m bare-earth DEM; Hawker et al. 2022) | Terrain (main) | University of Bristol data repository | Download, no login | CC BY-NC-SA 4.0 (non-commercial) |
| Copernicus DEM GLO-30 | Terrain comparison; geocoding the radar (it is a surface model, like what the radar sees) | AWS Open Data, `copernicus-dem-30m` | No login | Free licence (ESA-User licence for the use of CCM); credit required (below) |
| ESA WorldCover 10 m 2021 v200 | Manning's n by land cover | AWS, `esa-worldcover` | No login | CC BY 4.0 |
| JRC Global Surface Water v1.5 (1984-2024), occurrence | River channel and permanent water (v1.4 until 21 Nov 2026) | JRC's GSW host (CloudFerro S3, `global-surface-water/download2024`) | No login | Free of charge, without restriction of use (Copernicus); credit and citation required (below) |
| WorldPop 2020, Nigeria, constrained to building footprints (about 100 m) | People living in the flooded area | data.worldpop.org | No login | CC BY 4.0; cite Bondarenko et al. (2020), doi:10.5258/SOTON/WP00682 |
| GEOGloWS ECMWF Streamflow v2, retrospective daily | Inflow discharge (Niger, Benue) and a check below the confluence | REST API, geoglows.ecmwf.int | No login | CC BY 4.0 |
| Sentinel-1A GRD (IW, VV), 6 dates | Observed water and flood extent | Microsoft Planetary Computer, `sentinel-1-grd` | No login (anonymous SAS token) | Copernicus Sentinel data terms (free and open) |
| GloFAS historical reanalysis | Second inflow estimate (planned) | Copernicus EWDS | Free account (user) | CEMS-FLOODS licence |

GEOGloWS reaches (main stems, found by `scripts/find_reaches.py`; the API's lat/lon lookup returns side streams here):

| Name | river_id | Point | 1 Oct 2022 flow | 2022 peak |
|---|---|---|---|---|
| Niger above Lokoja | 140651997 | 8.15 N, 6.73 E | 18,072 m3/s | 21,117 m3/s on 7 Oct |
| Benue above Lokoja | 140745190 | 8.00 N, 7.50 E (50 km upstream of the domain) | 13,990 m3/s | 18,176 m3/s on 3 Sep |
| Niger below the confluence | 140686987 | 7.55 N, 6.73 E | 33,187 m3/s | 36,240 m3/s on 7 Oct |

Sentinel-1 scenes (relative orbit 30, ascending, about 17:46 UTC):

| Date | Role | Scene |
|---|---|---|
| 15 Feb 2022 | Dry-season reference | S1A_IW_GRDH_1SDV_20220215T174557_20220215T174622_041927_04FE12 |
| 11 Mar 2022 | Dry-season reference | S1A_IW_GRDH_1SDV_20220311T174557_20220311T174622_042277_050A05 |
| 19 Sep 2022 | Flood (rising) | S1A_IW_GRDH_1SDV_20220919T174606_20220919T174631_045077_0562F1 |
| 13 Oct 2022 | Flood (just after the peak) | S1A_IW_GRDH_1SDV_20221013T174607_20221013T174632_045427_056EAB |
| 25 Oct 2022 | Flood (falling) | S1A_IW_GRDH_1SDV_20221025T174607_20221025T174632_045602_0573DD |
| 6 Nov 2022 | Flood (late recession) | S1A_IW_GRDH_1SDV_20221106T174607_20221106T174632_045777_0579C8 |

No scene exists for 1 Oct 2022 on this track in the catalogue. The Charter activation 777 maps (NASRDA, 10 Oct 2022) remain a
possible visual cross-check.

## Required credits and the licence of what we publish

Figures, maps and model outputs made from these data are shared under **CC BY-NC-SA 4.0**
(non-commercial, with credit, under the same licence), because FABDEM's licence requires it and
it is the most restrictive of the inputs. The code is MIT. The credits below are the wording each
provider asks for; `src/ambaliya/credits.py` holds them for the figures and the exported maps.

| Data | Credit (verbatim) | Checked on 19 Nov 2026 against |
|---|---|---|
| Sentinel-1 | Contains modified Copernicus Sentinel data 2022 | European Commission, "Legal notice on the use of Copernicus Sentinel Data and Service Information" (sentinels.copernicus.eu) |
| Copernicus DEM GLO-30 (modified) | Produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved | Copernicus Data Space Ecosystem, COP-DEM collection page |
| ESA WorldCover | © ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed by ESA WorldCover consortium; cite Zanaga et al. (2022), doi:10.5281/zenodo.7254221 | esa-worldcover.org, data access page |
| JRC Global Surface Water | Source: EC JRC/Google; cite Pekel et al. (2016), doi:10.1038/nature20584 | global-surface-water.appspot.com, download page |
| WorldPop 2020 (constrained) | No set sentence: CC BY 4.0 with the citation Bondarenko M., Kerr D., Sorichetta A., and Tatem, A.J. 2020. Census/projection-disaggregated gridded population datasets for 51 countries across sub-Saharan Africa in 2020 using building footprints. WorldPop, University of Southampton, UK. doi:10.5258/SOTON/WP00682 | hub.worldpop.org (licence in the page footer; citation on the dataset's DOI page); DOI metadata also checked on DataCite |
| GEOGloWS | Contains information from the GEOGloWS ECMWF Streamflow Service which is made available under the CC BY 4.0 licence (indicate changes: here, discharge scaled in calibration) | geoglows.ecmwf.int/license; AWS registry geoglows-v2 |
| FABDEM v1-2 | CC BY-NC-SA 4.0; cite Hawker et al. (2022), doi:10.1088/1748-9326/ac4d4f | **Not re-checked:** the University of Bristol page timed out and the journal page refuses automated readers. The licence is as recorded at download on 15 Nov. Check it in a browser before release |

## Known data issues

- **JRC Global Surface Water v1.4 is deprecated** (JRC: in versions 1.2 to 1.4 the years added after
  v1.0 "were not processed in a way fully consistent with the original Occurrence calculation").
  The model switched to v1.5 on 21 Nov 2026 and every run was repeated. Over the domain the two
  versions agree on 99.8 % of 30 m pixels at both thresholds used (75 % for the river channel, 50 %
  for normal water); v1.5 has 6 km2 more normal water and 3 km2 less channel. The v1.4 runs are kept
  under `runs_gsw_v1_4/` for comparison.
- **The JRC host's IPv4 address is missing from some DNS resolvers** (21 Nov 2026): the router's
  resolver returned only an IPv6 address, which this network cannot reach. The file was fetched with
  `curl --resolve s3.waw4-1.cloudferro.com:443:194.146.52.75` (the address from public DNS; TLS still
  checks the certificate) and then logged by `scripts/fetch_static_data.py gsw_v1_5`.

## Context sources (for the README and report)

- NEMA year-end figures for the 2022 floods: 662 deaths, 2,430,445 people displaced (reported January 2023).
- Copernicus GloFAS news: "Floods in Nigeria, June to September 2022".
- Charter activation 777: https://download.disasterscharter.org/web/guest/activations/-/article/flood-large-in-nigeria-activation-777-

## Download log

Sizes and SHA-256 hashes are in `D:\ambaliya-data\raw\downloads.json` (first 12 hex digits shown here).

| Date | File | Source | Size | Approved by the user | Stored at | SHA-256 |
|---|---|---|---|---|---|---|
| 2026-11-15 | Copernicus_DSM_COG_10_N07_00_E006_00_DEM.tif | AWS Open Data | 45.9 MB | yes, 15 Nov | raw/glo30/ | 2e9d77cebb66 |
| 2026-11-15 | Copernicus_DSM_COG_10_N07_00_E007_00_DEM.tif | AWS Open Data | 45.5 MB | yes, 15 Nov | raw/glo30/ | 369d2294e84c |
| 2026-11-15 | Copernicus_DSM_COG_10_N08_00_E006_00_DEM.tif | AWS Open Data | 46.4 MB | yes, 15 Nov | raw/glo30/ | b8c33b27183d |
| 2026-11-15 | Copernicus_DSM_COG_10_N08_00_E007_00_DEM.tif | AWS Open Data | 45.0 MB | yes, 15 Nov | raw/glo30/ | 8068976407d7 |
| 2026-11-15 | ESA_WorldCover_10m_2021_v200_N06E006_Map.tif | AWS (ESA) | 163.7 MB | yes, 15 Nov | raw/worldcover/ | f5c33a6ab42a |
| 2026-11-15 | occurrence_0E_10Nv1_4_2021.tif | Google Cloud (JRC) | 37.6 MB | yes, 15 Nov | raw/gsw/ | 7cc1204a3940 |
| 2026-11-15 | N00E000-N10E010_FABDEM_V1-2.zip | University of Bristol | 1146.2 MB | yes, 15 Nov | raw/fabdem/ | bfd7321497d7 |
| 2026-11-15 | niger_upstream_140651997_19900101_20231231.csv | GEOGloWS API | 0.4 MB | yes, 15 Nov | raw/geoglows/ | 1975a8d6713e |
| 2026-11-15 | benue_upstream_140745190_19900101_20231231.csv | GEOGloWS API | 0.4 MB | yes, 15 Nov | raw/geoglows/ | d0866213b4d8 |
| 2026-11-15 | niger_downstream_140686987_19900101_20231231.csv | GEOGloWS API | 0.4 MB | yes, 15 Nov | raw/geoglows/ | e81f94c64759 |
| 2026-11-15 | niger_upstream_140668011_19900101_20231231.csv (a side stream, kept, unused) | GEOGloWS API | 0.4 MB | yes, 15 Nov | raw/geoglows/_unused/ | eaef2049e03a |
| 2026-11-15 | About 75 reach probes of under 1 kB each (finding the main stems) | GEOGloWS API | < 0.1 MB | within the 15 Nov approval | not kept | |
| 2026-11-15 | Sentinel-1 VV windows, 6 dates, 2x overview (20 m), plus annotation/calibration/noise XML | Planetary Computer | 6 x ~34 MB transferred; 42 MB each uncompressed | yes, 15 Nov (<= ~400 MB) | raw/s1/<scene>/ | |
| 2026-11-15 | Sentinel-1 VV window, 13 Oct 2022, full resolution (first attempt, kept compressed) | Planetary Computer | 136 MB transferred | yes, 15 Nov (same approval) | raw/s1/<13 Oct scene>/fullres/ | |
| 2026-11-21 | nga_ppp_2020_constrained.tif | WorldPop | 52.4 MB | yes, 20 Nov | raw/worldpop/ | 280dddb0f6fd |
| 2026-11-21 | occurrence_0E_10N_v1_5_2024.tif | JRC GSW (CloudFerro) | 46.4 MB | yes, 20 Nov | raw/gsw/ | 7079d7e89d8f |

Total Sentinel-1 transfer: about 340 MB (approved: at most ~400 MB). Total on D: for raw data: about 1.85 GB.
