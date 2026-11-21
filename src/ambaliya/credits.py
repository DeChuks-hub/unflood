"""Credits, licence and disclaimer for every map, figure and file made from the data.

The wording of each credit is the one its provider asks for (checked 19 Nov 2026; docs/DATA.md
records where). Anything derived from FABDEM inherits its licence, CC BY-NC-SA 4.0, the most
restrictive of the inputs, so the maps and figures are shared under it. The code is MIT.
"""

from __future__ import annotations

LICENCE = (
    "CC BY-NC-SA 4.0 (https://creativecommons.org/licenses/by-nc-sa/4.0/): derived from FABDEM, "
    "the most restrictive licence among the inputs. Non-commercial use, with credit, under the "
    "same licence."
)

CREDITS = (
    "Contains modified Copernicus Sentinel data 2022.",
    "Terrain: FABDEM v1-2 (Hawker et al. 2022), CC BY-NC-SA 4.0.",
    (
        "Produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space "
        "GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved."
    ),
    (
        "© ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data (2021) processed "
        "by ESA WorldCover consortium."
    ),
    "Surface water: Source: EC JRC/Google (Pekel et al. 2016).",
    (
        "Population: WorldPop (www.worldpop.org), 2020 estimates constrained to building "
        "footprints (Bondarenko et al. 2020, doi:10.5258/SOTON/WP00682), CC BY 4.0."
    ),
    (
        "Contains information from the GEOGloWS ECMWF Streamflow Service which is made available "
        "under the CC BY 4.0 licence (https://creativecommons.org/licenses/by/4.0/); discharge "
        "scaled in calibration."
    ),
)

DISCLAIMER = (
    "Research output from a model with known errors: it floods too much and fails on the "
    "recession (README, Limitations). Not a flood warning or an official flood map."
)

# One line for the corner of a map figure; the full credits are in docs/DATA.md.
FIGURE_CREDIT = (
    "Contains modified Copernicus Sentinel data 2022; terrain FABDEM (CC BY-NC-SA 4.0) and "
    "Copernicus WorldDEM-30; water EC JRC/Google. Full credits: docs/DATA.md"
)
