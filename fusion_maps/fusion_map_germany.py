# coding=utf-8

"""
Map of fusion research and industry locations in Germany.

Colour = approach (stellarator, tokamak, laser, materials & technology)
Shape  = who (circle: research centre / university,
              square: company,
              star:   planned fusion facility)

The script write a PDF and a PNG of the full map by default.

Requirements: Python 3 and matplotlib.
The state boundaries (GeoJSON) are downloaded once from GitHub, see
https://github.com/isellsoap/deutschlandGeoJSON, and then read from the local file.
This repository is licensed under The Unlicense, so we can do what we want with it.
It is also forked into https://github.com/alfkoehn/deutschlandGeoJSON (from where
the data is actually downloaded).

To add or move a location: edit the LOCATIONS list below.

WARNING: This file was written in rush, shortly before a conference talk.
         The code is thus not in a nice form. It works, that was what mattered
         the night before the conference.
"""

__author__      = 'Alf Köhn-Seemann'
__email__       = 'koehn@igvp.uni-stuttgart.de'
__copyright__   = 'University of Stuttgart'
__license__     = 'MIT'


# import standard modules
import json
import math
import os
import urllib.request

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.transforms import offset_copy

###############################################################################
# global variables for setting everything up
###############################################################################
# Germany-state boundaries
GEOJSON_URL  = ("https://raw.githubusercontent.com/alfkoehn/deutschlandGeoJSON/"
                "main/2_bundeslaender/3_mittel.geo.json")
GEOJSON_FILE = "bundeslaender_mittel.geo.json"

# plot settings
FNAME_PLOT = "fusion_map_germany"
# Ffigure size in cm (15 x 7.5 cm fits below a frame title on a 16:9 beamer slide)
FIG_WIDTH_CM  = 15.0    
FIG_HEIGHT_CM = 7.5

# visible map area (degrees), wide in longitude to leave room for labels and legend.
LON_MIN = 0.5
LAT_MIN = 46.95
LAT_MAX = 55.30

# top-left corner of the legend (degrees)
LEGEND_LON = 19.5
LEGEND_LAT = 54.95

# Simple projection: x = longitude * cos(reference latitude), y = latitude
REFERENCE_LATITUDE = 51.0

# font settings
FONT_FAMILY      = ["Helvetica", "Arial", "Liberation Sans", "TeX Gyre Heros", "DejaVu Sans"]
FONT_SIZE_HEADER = 6.3     # city name in a label
FONT_SIZE_ENTRY  = 5.8     # institution name in a label
FONT_SIZE_LEGEND = 6.0
FONT_SIZE_SOURCE = 4.3

# color in html-format
TEXT_COLOUR         = "#222222"
MUTED_TEXT_COLOUR   = "#666666"
LAND_COLOUR         = "#ECECEA"
STATE_BORDER_COLOUR = "#FFFFFF"
LEADER_COLOUR       = "#8A8A8A"
MARKER_EDGE_COLOUR  = "#333333"

# spacing in points (1 pt = 1/72 inch)
MARKER_SPACING_PT = 5.6    # distance between markers in a cluster on the map
LINE_SPACING_PT = 7.2      # distance between lines in a label
SYMBOL_GAP_PT = 3.0        # gap between label anchor and the symbol
TEXT_GAP_PT = 7.5          # gap between label anchor and the text

# switch for showing sources
SHOW_SOURCES = True

# colors by approach (Okabe-Ito colours, checked for colour-blind separation)
APPROACHES = {
    "stellarator": {"colour": "#0072B2", "legend": "Stellarator (magnetic confinement)"},
    "tokamak":     {"colour": "#CC79A7", "legend": "Tokamak (magnetic confinement)"},
    "laser":       {"colour": "#E69F00", "legend": "Laser (inertial) fusion"},
    "technology":  {"colour": "#009E73", "legend": "Materials, fuel cycle, technology"},
}

# marker by sector, in the order they are drawn and listed
SECTORS = {
    "research": {"marker": "o", "size": 5.0, "legend": "Research centre / university"},
    "industry": {"marker": "s", "size": 4.4, "legend": "Company"},
    "plant":    {"marker": "*", "size": 7.5, "legend": "Planned fusion facility"},
}
SECTOR_ORDER = ["research", "industry", "plant"]

# color explained in the legend: a flat bar (corner points of a rectangle)
SWATCH_SHAPE = [(-1.0, -0.45), (1.0, -0.45), (1.0, 0.45), (-1.0, 0.45), (-1.0, -0.45)]

###############################################################################


# ---------------------------------------------------------------------------
# Data
#
# lon, lat           position of the location
# draw_lon/lat       optional: where the markers are drawn, if they have to be
#                    moved a little to avoid overlap with a neighbour
# label_lon/lat      where the label starts (the leader line ends here)
# label_side         "east": label text runs to the right of the anchor
#                    "west": label text ends at the anchor (right-aligned)
# entries            institutions; "approaches" holds one or two keys of APPROACHES
#                    (two keys give a half/half marker)
# ---------------------------------------------------------------------------

LOCATIONS = [
    {
        "city": "Munich & Garching",
        "hub": "STRIDE",
        "lon": 11.62, "lat": 48.20,
        "draw_lon": 11.78, "draw_lat": 48.18,
        "label_lon": 13.55, "label_lat": 49.55, "label_side": "east",
        "entries": [
            {"name": "IPP (ASDEX Upgrade)", "sector": "research",
             "approaches": ["tokamak", "stellarator"]},
            {"name": "TUM (incl. FRM II)", "sector": "research",
             "approaches": ["tokamak", "technology"]},
            {"name": "LMU (incl. CALA laser centre)", "sector": "research",
             "approaches": ["laser"]},
            {"name": "Proxima Fusion", "sector": "industry", "approaches": ["stellarator"]},
            {"name": "Gauss Fusion", "sector": "industry", "approaches": ["stellarator"]},
            {"name": "Starforge", "sector": "industry", "approaches": ["tokamak"]},
            {"name": "Marvel Fusion", "sector": "industry", "approaches": ["laser"]},
            {"name": "Alpha demonstrator (Proxima)", "sector": "plant",
             "approaches": ["stellarator"]},
        ],
    },
    {
        "city": "Augsburg",
        "hub": "",
        "lon": 10.90, "lat": 48.37,
        "label_lon": 10.45, "label_lat": 47.52, "label_side": "east",
        "entries": [
            # Experimental Plasma Physics (U. Fantz): ion sources for neutral beam heating
            {"name": "Uni Augsburg", "sector": "research", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Gundremmingen",
        "hub": "STRIDE",
        "lon": 10.40, "lat": 48.51,
        "label_lon": 9.70, "label_lat": 47.45, "label_side": "west",
        "entries": [
            {"name": "Stellaris power plant (Proxima)", "sector": "plant",
             "approaches": ["stellarator"]},
        ],
    },
    {
        "city": "Ulm",
        "hub": "",
        "lon": 9.96, "lat": 48.42,
        "draw_lon": 9.88, "draw_lat": 48.38,
        "label_lon": 9.25, "label_lat": 48.05, "label_side": "west",
        "entries": [
            # IPP scientists as apl. professors / lecturers: tokamak physics and
            # heating (E. Poli), divertor & materials technology (J.-H. You)
            {"name": "Uni Ulm", "sector": "research",
             "approaches": ["tokamak", "technology"]},
        ],
    },
    {
        "city": "Stuttgart",
        "hub": "",
        "lon": 9.11, "lat": 48.75,
        "label_lon": 7.70, "label_lat": 48.35, "label_side": "west",
        "entries": [
            # TJ-K stellarator; microwave heating and diagnostics for fusion devices
            {"name": "Uni Stuttgart", "sector": "research",
             "approaches": ["stellarator", "technology"]},
        ],
    },
    {
        "city": "Karlsruhe",
        "hub": "MAT-TRIx",
        "lon": 8.43, "lat": 49.10,
        "label_lon": 7.25, "label_lat": 49.18, "label_side": "west",
        "entries": [
            {"name": "KIT", "sector": "research", "approaches": ["technology"]},
            {"name": "Kyoto Fusioneering", "sector": "industry", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Darmstadt",
        "hub": "",
        "lon": 8.65, "lat": 49.88,
        "draw_lon": 8.86, "draw_lat": 50.00,
        "label_lon": 9.50, "label_lat": 50.02, "label_side": "east",
        "entries": [
            {"name": "TU Darmstadt", "sector": "research", "approaches": ["laser"]},
            {"name": "GSI (PHELIX laser)", "sector": "research", "approaches": ["laser"]},
            {"name": "Focused Energy", "sector": "industry", "approaches": ["laser"]},
        ],
    },
    {
        "city": "Biblis",
        "hub": "VEGA",
        "lon": 8.41, "lat": 49.71,
        "draw_lon": 8.33, "draw_lat": 49.67,
        "label_lon": 7.25, "label_lat": 49.80, "label_side": "west",
        "entries": [
            {"name": "Laser fusion pilot plant (Focused)", "sector": "plant",
             "approaches": ["laser"]},
        ],
    },
    {
        "city": "Jülich",
        "hub": "",
        "lon": 6.41, "lat": 50.91,
        "label_lon": 5.30, "label_lat": 51.25, "label_side": "west",
        "entries": [
            {"name": "Forschungszentrum Jülich", "sector": "research",
             "approaches": ["technology"]},
        ],
    },
    {
        "city": "Aachen",
        "hub": "",
        "lon": 6.08, "lat": 50.78,
        "draw_lon": 5.95, "draw_lat": 50.72,
        "label_lon": 5.10, "label_lat": 50.65, "label_side": "west",
        "entries": [
            # laser fusion work at Fraunhofer ILT (partner in LLNL-led IFE hub)
            {"name": "Fraunhofer ILT", "sector": "research", "approaches": ["laser"]},
            # fusion theses with FZ Jülich IFN-1 (plasma-wall interaction, materials)
            {"name": "RWTH Aachen", "sector": "research", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Düsseldorf",
        "hub": "",
        "lon": 6.79, "lat": 51.19,
        "label_lon": 5.60, "label_lat": 51.85, "label_side": "west",
        "entries": [
            # fusion theses with FZ Jülich IFN-1
            {"name": "HHU Düsseldorf", "sector": "research", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Bochum",
        "hub": "",
        "lon": 7.27, "lat": 51.45,
        "label_lon": 6.30, "label_lat": 52.45, "label_side": "west",
        "entries": [
            # professorship of the FZ Jülich IFN-1 director (plasma-material interaction)
            {"name": "Ruhr-Uni Bochum", "sector": "research", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Jena",
        "hub": "",
        "lon": 11.59, "lat": 50.93,
        "label_lon": 12.70, "label_lat": 50.55, "label_side": "east",
        "entries": [
            {"name": "Uni Jena | HI Jena", "sector": "research", "approaches": ["laser"]},
            {"name": "Fraunhofer IOF", "sector": "research", "approaches": ["laser"]},
        ],
    },
    {
        "city": "Hermsdorf",
        "hub": "",
        "lon": 11.51, "lat": 50.33,
        "label_lon": 10.50, "label_lat": 51.05, "label_side": "west",
        "entries": [
            # has location in Hermsdort and Dresden
            {"name": "Fraunhofer IKTS", "sector": "research", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Dresden",
        "hub": "",
        "lon": 13.85, "lat": 51.05,
        "label_lon": 14.90, "label_lat": 51.45, "label_side": "east",
        "entries": [
            {"name": "HZDR", "sector": "research", "approaches": ["laser"]},
            {"name": "TU Dresden", "sector": "research", "approaches": ["technology"]},
            # has location in Hermsdort and Dresden
            {"name": "Fraunhofer IKTS", "sector": "research", "approaches": ["technology"]},
        ],
    },
    {
        "city": "Hamburg & Schenefeld",
        "hub": "VEGA",
        "lon": 9.86, "lat": 53.58,
        "label_lon": 8.70, "label_lat": 54.10, "label_side": "west",
        "entries": [
            {"name": "DESY | Uni Hamburg", "sector": "research",
             "approaches": ["laser", "technology"]},
            {"name": "European XFEL", "sector": "research", "approaches": ["laser"]},
        ],
    },
    {
        "city": "Kiel",
        "hub": "",
        "lon": 10.13, "lat": 54.32,
        "label_lon": 9.40, "label_lat": 54.95, "label_side": "west",
        "entries": [
            {"name": "Uni Kiel", "sector": "research", "approaches": ["laser"]},
        ],
    },
    {
        "city": "Rostock",
        "hub": "",
        "lon": 12.13, "lat": 54.09,
        "label_lon": 12.40, "label_lat": 54.88, "label_side": "east",
        "entries": [
            {"name": "Uni Rostock", "sector": "research", "approaches": ["laser"]},
        ],
    },
    {
        "city": "Greifswald",
        "hub": "",
        "lon": 13.40, "lat": 54.08,
        "label_lon": 14.60, "label_lat": 54.20, "label_side": "east",
        "entries": [
            {"name": "IPP (Wendelstein 7-X)", "sector": "research",
             "approaches": ["stellarator"]},
            {"name": "Uni Greifswald", "sector": "research", "approaches": ["stellarator"]},
        ],
    },
]

HUB_LINES = [
    "National fusion hubs (BMFTR, 2026)",
    "STRIDE: magnetic fusion",
    "VEGA: laser fusion",
    "MAT-TRIx: fuel cycle & materials",
]

# For the original set of locations, a list from Hightech Agenda Deutschland was taken,
# together with press releases of the BMFTR fusion hubs (Jul 2026); further data (i.e.
# locations) were added by Alf Köhn-Seemann.
# The boundaries of Germany and its state are from a source as listed in the beginning
# of this script (for the license see above)
SOURCE_LINES = [
    "Boundaries: GADM via deutschlandGeoJSON.",
    #" ",
    "Plot: Alf Köhn-Seemann CC BY 4.0", 
]
###############################################################################


# ---------------------------------------------------------------------------
# helper functions
# ---------------------------------------------------------------------------

def download_geojson():
    """
    Download Germany's state boundaries once; afterwards the local file is used.
    """
    if not os.path.exists(GEOJSON_FILE):
        print("Downloading", GEOJSON_URL)
        urllib.request.urlretrieve(GEOJSON_URL, GEOJSON_FILE)
    with open(GEOJSON_FILE, encoding="utf-8") as f:
        data = json.load(f)
    return data


def project(lon, lat):
    """
    Convert longitude/latitude (degrees) to map coordinates.
    """
    x = lon * math.cos(math.radians(REFERENCE_LATITUDE))
    y = lat
    return x, y


def marker_position(location):
    """
    Map coordinates where the markers of a location are drawn.
    """
    if "draw_lon" in location:
        return project(location["draw_lon"], location["draw_lat"])
    return project(location["lon"], location["lat"])


def shifted(ax, dx_pt, dy_pt):
    """
    Transform: data coordinates, shifted by (dx_pt, dy_pt) points on the page.
    """
    return offset_copy(ax.transData, fig=ax.figure, x=dx_pt, y=dy_pt, units="points")


def draw_germany(ax, geojson):
    """
    Fill every federal state in light grey; white lines separate the states.
    """
    for feature in geojson["features"]:
        geometry = feature["geometry"]
        if geometry["type"] == "Polygon":
            polygons = [geometry["coordinates"]]
        else:
            polygons = geometry["coordinates"]       # MultiPolygon

        for polygon in polygons:
            outer_ring = polygon[0]                  # inner rings (holes) are ignored
            xs = []
            ys = []
            for lon, lat in outer_ring:
                x, y = project(lon, lat)
                xs.append(x)
                ys.append(y)
            ax.fill(xs, ys, facecolor=LAND_COLOUR, edgecolor=STATE_BORDER_COLOUR,
                    linewidth=0.5, zorder=1)


def draw_symbol(ax, x, y, dx_pt, dy_pt, sector, approaches):
    """
    Draw one marker. Two approaches give a half/half marker.
    """
    first_colour = APPROACHES[approaches[0]]["colour"]
    if len(approaches) == 2:
        second_colour = APPROACHES[approaches[1]]["colour"]
        fill_style = "left"
    else:
        second_colour = first_colour
        fill_style = "full"

    ax.plot(x, y,
            marker=SECTORS[sector]["marker"],
            markersize=SECTORS[sector]["size"],
            markerfacecolor=first_colour,
            markerfacecoloralt=second_colour,
            fillstyle=fill_style,
            markeredgecolor=MARKER_EDGE_COLOUR,
            markeredgewidth=0.4,
            linestyle="none",
            transform=shifted(ax, dx_pt, dy_pt),
            zorder=4)


def entries_of_sector(location, sector):
    """
    All entries of one location that belong to one sector.
    """
    result = []
    for entry in location["entries"]:
        if entry["sector"] == sector:
            result.append(entry)
    return result


def sorted_entries(location):
    """
    Entries sorted by sector: research first, then companies, then facilities.
    """
    result = []
    for sector in SECTOR_ORDER:
        result = result + entries_of_sector(location, sector)
    return result


def is_visible(location, sectors_shown):
    """
    True if at least one entry of this location is shown in this step.
    """
    for entry in location["entries"]:
        if entry["sector"] in sectors_shown:
            return True
    return False


def draw_cluster(ax, location, sectors_shown):
    """
    Markers at the location: one row per sector, rows stacked downwards.

    The layout uses all entries, so markers do not move between build-up steps.
    """
    x, y = marker_position(location)

    rows = []
    for sector in SECTOR_ORDER:
        row = entries_of_sector(location, sector)
        if len(row) > 0:
            rows.append(row)

    total_height = (len(rows) - 1) * MARKER_SPACING_PT
    for row_index, row in enumerate(rows):
        dy = total_height / 2 - row_index * MARKER_SPACING_PT
        row_width = (len(row) - 1) * MARKER_SPACING_PT
        for column_index, entry in enumerate(row):
            if entry["sector"] not in sectors_shown:
                continue
            dx = -row_width / 2 + column_index * MARKER_SPACING_PT
            draw_symbol(ax, x, y, dx, dy, entry["sector"], entry["approaches"])


def draw_label(ax, location, sectors_shown):
    """
    Leader line, city name (with hub) and one line per institution.
    """
    x, y = marker_position(location)
    label_x, label_y = project(location["label_lon"], location["label_lat"])

    ax.plot([x, label_x], [y, label_y], color=LEADER_COLOUR, linewidth=0.45, zorder=2)

    if location["label_side"] == "east":
        direction = 1
        alignment = "left"
    else:
        direction = -1
        alignment = "right"

    header = location["city"]
    if location["hub"] != "":
        header = header + " (" + location["hub"] + ")"
    ax.text(label_x, label_y, header,
            fontsize=FONT_SIZE_HEADER, fontweight="bold", color=TEXT_COLOUR,
            ha=alignment, va="center",
            transform=shifted(ax, direction * 1.5, 0), zorder=5)

    for line_index, entry in enumerate(sorted_entries(location)):
        if entry["sector"] not in sectors_shown:
            continue
        dy = -(line_index + 1) * LINE_SPACING_PT
        draw_symbol(ax, label_x, label_y, direction * SYMBOL_GAP_PT, dy,
                    entry["sector"], entry["approaches"])
        ax.text(label_x, label_y, entry["name"],
                fontsize=FONT_SIZE_ENTRY, color=TEXT_COLOUR,
                ha=alignment, va="center",
                transform=shifted(ax, direction * TEXT_GAP_PT, dy), zorder=5)


def draw_legend(ax, lon, lat):
    """
    Legend in the free space to the right of the map.
    """
    x, y = project(lon, lat)
    line = 0

    ax.text(x, y, "Approach (colour)", fontsize=FONT_SIZE_LEGEND, fontweight="bold",
            color=TEXT_COLOUR, va="center", transform=shifted(ax, 0, 0))
    for key in APPROACHES:
        line = line + 1
        dy = -line * LINE_SPACING_PT * 1.15
        ax.plot(x, y, marker=SWATCH_SHAPE, markersize=7,
                markerfacecolor=APPROACHES[key]["colour"], markeredgecolor="none",
                linestyle="none", transform=shifted(ax, 3, dy))
        ax.text(x, y, APPROACHES[key]["legend"], fontsize=FONT_SIZE_LEGEND,
                color=TEXT_COLOUR, va="center", transform=shifted(ax, TEXT_GAP_PT + 2, dy))

    line = line + 1.6
    dy = -line * LINE_SPACING_PT * 1.15
    ax.text(x, y, "Who (shape)", fontsize=FONT_SIZE_LEGEND, fontweight="bold",
            color=TEXT_COLOUR, va="center", transform=shifted(ax, 0, dy))
    for sector in SECTOR_ORDER:
        line = line + 1
        dy = -line * LINE_SPACING_PT * 1.15
        ax.plot(x, y, marker=SECTORS[sector]["marker"], markersize=SECTORS[sector]["size"],
                markerfacecolor="#B8B8B8", markeredgecolor=MARKER_EDGE_COLOUR,
                markeredgewidth=0.4, linestyle="none", transform=shifted(ax, 3, dy))
        ax.text(x, y, SECTORS[sector]["legend"], fontsize=FONT_SIZE_LEGEND,
                color=TEXT_COLOUR, va="center", transform=shifted(ax, TEXT_GAP_PT + 2, dy))

    line = line + 1
    dy = -line * LINE_SPACING_PT * 1.15
    draw_symbol(ax, x, y, 3, dy, "research", ["stellarator", "tokamak"])
    ax.text(x, y, "Half/half: two approaches", fontsize=FONT_SIZE_LEGEND,
            color=TEXT_COLOUR, va="center", transform=shifted(ax, TEXT_GAP_PT + 2, dy))

    line = line + 0.6
    for index, text in enumerate(HUB_LINES):
        line = line + 1
        dy = -line * LINE_SPACING_PT * 1.15
        if index == 0:
            weight = "bold"
        else:
            weight = "normal"
        ax.text(x, y, text, fontsize=FONT_SIZE_LEGEND, fontweight=weight,
                color=TEXT_COLOUR, va="center", transform=shifted(ax, 0, dy))

    if SHOW_SOURCES:
        line = line + 0.8
        for text in SOURCE_LINES:
            line = line + 0.75
            dy = -line * LINE_SPACING_PT * 1.15
            ax.text(x, y, text, fontsize=FONT_SIZE_SOURCE, color=MUTED_TEXT_COLOUR,
                    va="center", transform=shifted(ax, 0, dy))


def make_map(geojson, sectors_shown, file_stem):
    """
    Draw one complete map and save it as PDF and PNG.
    """
    fig_width_in = FIG_WIDTH_CM / 2.54
    fig_height_in = FIG_HEIGHT_CM / 2.54
    fig = plt.figure(figsize=(fig_width_in, fig_height_in))
    ax = fig.add_axes([0, 0, 1, 1])

    # Choose the longitude range so that x and y have the same scale
    lat_range = LAT_MAX - LAT_MIN
    x_range = lat_range * fig_width_in / fig_height_in
    x_min, y_min = project(LON_MIN, LAT_MIN)
    ax.set_xlim(x_min, x_min + x_range)
    ax.set_ylim(LAT_MIN, LAT_MAX)
    ax.set_aspect("equal")
    ax.axis("off")

    draw_germany(ax, geojson)

    for location in LOCATIONS:
        if not is_visible(location, sectors_shown):
            continue
        draw_label(ax, location, sectors_shown)
        draw_cluster(ax, location, sectors_shown)

    draw_legend(ax, lon=LEGEND_LON, lat=LEGEND_LAT)

    fig.savefig(file_stem + ".pdf")
    fig.savefig(file_stem + ".png", dpi=400)
    plt.close(fig)
    print("Saved", file_stem + ".pdf", "and", file_stem + ".png")


def main():
    matplotlib.rcParams["font.family"] = "sans-serif"
    matplotlib.rcParams["font.sans-serif"] = FONT_FAMILY
    matplotlib.rcParams["pdf.fonttype"] = 42      # embed fonts as TrueType in the PDF

    geojson = download_geojson()

    # possible options for sectors_shown ["research", "industry", "plant"] (arbitrary combinations)
    sectors_shown =  ["research", "industry", "plant"]
    #suffix        = "step1"
    make_map(geojson, sectors_shown, FNAME_PLOT )


if __name__ == "__main__":
    main()

