"""Writes the battery page's data, its registry entry and README.md from the saved studies.

    python3 tools/export_web_data.py <site page folder> <site projects.json>

Run from the repository root after the studies and tests. It stops if a study no longer supports a
sentence in the templates.
"""

import re
import sys
from pathlib import Path
from types import SimpleNamespace

from page_export import require, study, write

COLUMNS, ROWS = 6, 4
CELLS = COLUMNS * ROWS
PLATE_HEIGHT = 8  # mm, only for the pack size in the page's game
SHOWN_SPACING = 2  # mm, the design most of the page talks about
MIDDLE_CELL = 8
FLAT_CELLS = 5  # in one of Sandia's stacks


def pack_defaults():
    text = Path("engine/include/battery/pack.hpp").read_text()
    return {name: float(value) for name, value in re.findall(r"(\w+) = (\d[\d.e-]*)", text)}


def pick(rows, **wanted):
    return [row for row in rows if all(row[key] == value for key, value in wanted.items())]


def pairs_alike(first, second):
    """How many pairs look the same as this one in a mirror, this one included."""

    def mirrored(cell, sideways, upright):
        row, column = divmod(cell, COLUMNS)
        return (ROWS - 1 - row if upright else row) * COLUMNS + (
            COLUMNS - 1 - column if sideways else column
        )

    turns = [(sideways, upright) for sideways in (False, True) for upright in (False, True)]
    return len({frozenset((mirrored(first, *t), mirrored(second, *t))) for t in turns})


def tried_pairs(design):
    """First cell, second cell and the number of burned cells."""
    return [
        tuple(map(int, pair))
        for pair in zip(design["first"], design["second"], design["burnt"], strict=True)
    ]


def spreading_pairs(design):
    return sum(
        pairs_alike(first, second) for first, second, burnt in tried_pairs(design) if burnt > 2
    )


def neighbour_pairs(results):
    """How many pairs sit side by side in the foam pack, and how many of those spread."""
    design = pick(results.together, filler="foam", spacing=SHOWN_SPACING, cooled=0)[0]
    side_by_side = [
        (pairs_alike(first, second), burnt)
        for first, second, burnt in tried_pairs(design)
        if second - first == COLUMNS or (second - first == 1 and second % COLUMNS)
    ]
    return sum(alike for alike, _ in side_by_side), sum(
        alike for alike, burnt in side_by_side if burnt > 2
    )


def smallest_safe_spacing(together, filler, cooled):
    """The spacing from which on no pair spreads."""
    designs = sorted(
        pick(together, filler=filler, cooled=cooled), key=lambda row: row["spacing"], reverse=True
    )
    safe = None
    for design in designs:
        if spreading_pairs(design):
            break
        safe = design["spacing"]
    return safe


def pack_size(defaults, spacing, cooled):
    """Liters, as the page's game counts them."""
    pitch = 2000 * defaults["radius"] + spacing
    height = 1000 * (defaults["height"] + 2 * defaults["tray_thickness"])
    return CELLS * pitch**2 * (height + PLATE_HEIGHT * cooled) / 1e6


def group_outcomes(results):
    """For every test of several cells: name, measured and modeled outcome, whether they agree.

    One kind of stack burned through in half of its tests, so there is nothing to agree with.
    """

    def stack_outcome(burnt):
        return "All burn" if burnt == FLAT_CELLS else "Stops"

    outcomes = []
    for row in results.pairs:
        spread = row["seconds"] >= 0
        outcomes.append(
            (
                f"3 cells, {100 * row['charge']:.0f}% charge, {row['spacing']:g} mm apart",
                "Spreads" if row["measured_spread"] else "Stops",
                "Spreads" if spread else "Stops",
                spread == bool(row["measured_spread"]),
            )
        )
    for row in results.stacks:
        measured, modeled = row["measured_burnt"], row["burnt"]
        name = (
            row["name"]
            .replace("Full,", "5 flat cells,")
            .replace("% charged, no plates", "% charge")
        )
        if "flat" not in name:
            name = f"5 flat cells, {name}"
        if measured == 0:
            outcomes.append((name, "Half burn", stack_outcome(modeled), None))
        else:
            agrees = stack_outcome(measured) == stack_outcome(modeled)
            outcomes.append((name, stack_outcome(measured), stack_outcome(modeled), agrees))
    return outcomes


def widest_burning(results):
    """The widest spacing at which one failed cell burns a whole open pack."""
    air = pick(results.designs, filler="air", cooled=0, cell=MIDDLE_CELL)
    return max(row["spacing"] for row in air if row["burnt"] == CELLS)


def strongest_heaters(results):
    """The two tests with the most power, as measured and modeled times, the stronger one last."""
    rows = sorted(results.heaters, key=lambda row: row["power"])[-2:]
    return [(row["measured"], row["model"]) for row in rows]


def least_worst_error(results):
    """The smallest worst error over the two strongest heaters, for any model whose times fall with
    power as slowly as this one's."""
    (weak, weak_model), (strong, strong_model) = strongest_heaters(results)
    level = weak * strong_model / weak_model
    return abs(level - strong) / (level + strong)


def load_results():
    results = SimpleNamespace(
        **{
            name: study(name)
            for name in (
                "heaters",
                "oven",
                "pairs",
                "stacks",
                "designs",
                "history",
                "changes",
                "meshes",
                "chance",
                "together",
            )
        }
    )
    results.errors = [abs(row["model"] / row["measured"] - 1) for row in results.heaters]
    results.outcomes = group_outcomes(results)
    results.filled = [row for row in results.chance if row["filler"] != "air"]
    results.defaults = pack_defaults()
    return results


def check_claims(results):
    one, two = results.history
    require(
        two["burnt"][-1] == CELLS and one["burnt"][-1] == 1,
        "the cell between two fires no longer burns the pack",
    )
    air = pick(results.designs, filler="air", cooled=0, cell=MIDDLE_CELL)
    require(
        [row["burnt"] for row in air]
        == [CELLS if row["spacing"] <= widest_burning(results) else 1 for row in air],
        "an open pack stops the fire in between",
    )
    require(
        all(row["burnt"] == 1 for row in results.designs if row["filler"] != "air"),
        "a filled pack spreads after one failure",
    )
    require(
        all(row["heat_error"] < 1e-6 for row in results.designs), "heat goes missing in a study"
    )
    require(
        not any(row["spread"] for row in pick(results.filled, failures=1, spacing=SHOWN_SPACING)),
        "a random filled pack spreads after one failure",
    )
    touching, spreading = neighbour_pairs(results)
    require(spreading < touching / 5, "failed neighbours often spread in foam")
    gel_alone, foam_alone = (
        spreading_pairs(pick(results.together, filler=filler, spacing=10, cooled=0)[0])
        for filler in ("aerogel", "foam")
    )
    require(gel_alone > foam_alone == 0, "aerogel is no longer worse than foam at wide spacing")
    misses = [
        (measured, modeled) for _, measured, modeled, right in results.outcomes if right is False
    ]
    require(misses == [("Stops", "All burn")], "the model misses more than one stack with plates")
    worst = max(range(len(results.errors)), key=results.errors.__getitem__)
    require(results.heaters[worst]["power"] > 60, "the worst heater test is not a strong one")
    simple = pick(results.meshes, mesh="one point per cell")
    detailed = [row for row in results.meshes if row not in simple]
    require(all(row["burnt"] == 0 for row in simple), "the simplest cell burns after all")
    require(
        all(row["burnt"] == (CELLS if row["failures"] == 2 else 1) for row in detailed),
        "a finer mesh changes the outcome",
    )


def chart_line(x, x_label, y_label, series, **more):
    return {
        "type": "line",
        "x": x,
        "xLabel": x_label,
        "yLabel": y_label,
        "digits": 0,
        "xDigits": 0,
        "markers": True,
        "series": [{"name": name, "y": y} for name, y in series],
        **more,
    }


def table(columns, rows):
    return {"type": "table", "columns": columns, "rows": rows}


def between_chart(results):
    one, two = results.history
    return chart_line(
        [round(t / 60, 2) for t in one["time"]],
        "Minutes after the failure",
        "Healthy cell, °C",
        [
            ("One burning neighbor", [round(v) for v in one["healthy"]]),
            ("Burning cells on both sides", [round(v) for v in two["healthy"]]),
        ],
        markers=False,
        xDigits=1,
        xTicks=[0, 5, 10, 15, 20],
        yRange=[0, 800],
        yTicks=[0, 200, 400, 600, 800],
    )


def pairs_chart(results):
    spacings = sorted({row["spacing"] for row in results.together})

    def shares(filler, cooled):
        designs = pick(results.together, filler=filler, cooled=cooled)
        by_spacing = {row["spacing"]: spreading_pairs(row) for row in designs}
        return [by_spacing[spacing] for spacing in spacings]

    return chart_line(
        spacings,
        "Spacing, mm",
        "Pairs that spread",
        [
            ("Foam", shares("foam", 0)),
            ("Aerogel", shares("aerogel", 0)),
            ("Foam with cooling plate", shares("foam", 1)),
        ],
        xTicks=spacings,
        yRange=[0, 100],
        yTicks=[0, 20, 40, 60, 80, 100],
    )


def air_table(results):
    air = pick(results.designs, filler="air", cooled=0, cell=MIDDLE_CELL)
    return table(
        ["Spacing", "Cells burned", "Last cell caught fire after"],
        [
            [
                f"{row['spacing']:g} mm",
                f"{row['burnt']} of {CELLS}",
                f"{row['last'] / 60:.1f} minutes" if row["burnt"] == CELLS else "Fire stops",
            ]
            for row in air
        ],
    )


def chance_table(results):
    names = {"air": "Only air", "foam": "Foam", "aerogel": "Aerogel"}
    rows = []
    for filler, name in names.items():
        for cooled in (0, 1):
            shares = []
            for failures in (1, 2):
                case = pick(
                    results.chance,
                    filler=filler,
                    cooled=cooled,
                    failures=failures,
                    spacing=SHOWN_SPACING,
                )[0]
                shares.append(f"{100 * case['spread'] / case['packs']:.1f}%")
            rows.append([name + (", cooling plate" if cooled else ""), *shares])
    return table(
        [f"{SHOWN_SPACING} mm spacing", "Spreads after one failure", "Spreads after two failures"],
        rows,
    )


def charge_table(results):
    by_name = {row["change"]: row for row in results.changes}
    foam = {100: by_name["as designed"]} | {
        charge: by_name[f"charge {charge}"] for charge in (90, 80, 70, 60, 50)
    }
    return table(
        ["Charge", "Only air", "Hottest other cell", "Foam", "Hottest other cell"],
        [
            [
                f"{charge}%",
                *[
                    text
                    for row in (by_name[f"open {charge}"], foam[charge])
                    for text in (
                        f"{row['burnt']} burn",
                        "Burns" if row["burnt"] > 1 else f"{row['neighbour']:.0f} °C",
                    )
                ],
            ]
            for charge in foam
        ],
    )


def heaters_table(results):
    return table(
        ["Tested by", "Heater", "Test", "Model", "Difference"],
        [
            [
                row["source"],
                f"{row['power']:.0f} W",
                f"{row['measured']:.0f} s",
                f"{row['model']:.0f} s",
                f"{100 * (row['model'] / row['measured'] - 1):+.0f}%",
            ]
            for row in results.heaters
        ],
    )


def groups_table(results):
    return table(
        ["Published test", "Test", "Model"],
        [
            [name, measured, f"{modeled} (wrong)" if right is False else modeled]
            for name, measured, modeled, right in results.outcomes
        ],
    )


def meshes_table(results):
    names = {
        "one point per cell": "One temperature per cell",
        "study": "Used in this project",
        "half step": "Same, half the time step",
        "finer": "Finer",
        "finest": "Finest",
    }
    rows = []
    for mesh, name in names.items():
        one, two = (pick(results.meshes, mesh=mesh, failures=n)[0] for n in (1, 2))
        pieces = "1" if mesh == "one point per cell" else str(one["nodes"])
        third = two["between_burnt_at"]
        rows.append(
            [
                name,
                pieces,
                str(one["burnt"]),
                str(two["burnt"]),
                f"{third:.0f} s" if third > 0 else "Never",
            ]
        )
    return table(
        [
            "Model",
            "Pieces per cell",
            "Burn after one failure",
            "Burn after two failures",
            "Cell between them burns after",
        ],
        rows,
    )


def share_spreading(results, **design):
    cases = pick(results.chance, **design)
    return f"{100 * sum(row['spread'] for row in cases) / sum(row['packs'] for row in cases):.0f}"


def numbers_for_text(results):
    defaults = results.defaults
    one, two = results.history
    together = results.together
    foam_pairs = pick(together, filler="foam", spacing=SHOWN_SPACING, cooled=0)[0]
    third_fire = pick(results.meshes, mesh="study", failures=2)[0]
    open_pack = {row["change"]: row for row in results.changes if row["change"].startswith("open")}
    charges = sorted((int(name.split()[1]) for name in open_pack), reverse=True)
    jump = next(row for row in results.pairs if row["seconds"] >= 0)
    foam_cooled = smallest_safe_spacing(together, "foam", 1)
    (weak, _), (strong, _) = strongest_heaters(results)
    touching, spreading = neighbour_pairs(results)
    return {
        "cells": str(CELLS),
        "filledPacks": f"{sum(row['packs'] for row in pick(results.filled, failures=1)):,}",
        "filledSpread": str(sum(row["spread"] for row in pick(results.filled, failures=1))),
        "foamPairs": str(spreading_pairs(foam_pairs)),
        "neighborPairs": str(touching),
        "neighborsSpread": str(spreading),
        "allPairs": str(CELLS * (CELLS - 1) // 2),
        "heaterError": f"{100 * sum(results.errors) / len(results.errors):.0f}",
        "heaterWorst": f"{100 * max(results.errors):.0f}",
        "heaterTests": {9: "nine"}[len(results.heaters)],
        "comparisons": str(len(results.heaters) + len(results.outcomes)),
        "shortSeconds": f"{defaults['short_seconds']:g}",
        "ovenLimit": str(max(row["oven"] for row in results.oven if row["seconds"] < 0)),
        "plateHeight": str(PLATE_HEIGHT),
        "foamBest": f"{pack_size(defaults, foam_cooled, True):.2f}",
        "trayThickness": f"{1000 * defaults['tray_thickness']:g}",
        "cellDiameter": f"{2000 * defaults['radius']:g}",
        "cellHeight": f"{1000 * defaults['height']:g}",
        "oneFire": f"{max(one['healthy']):.0f}",
        "betweenMinutes": f"{third_fire['between_burnt_at'] / 60:.1f}",
        "allMinutes": f"{third_fire['last'] / 60:.0f}",
        "foamAlone": str(smallest_safe_spacing(together, "foam", 0)),
        "foamCooled": str(foam_cooled),
        "gelCooled": str(smallest_safe_spacing(together, "aerogel", 1)),
        "airUnsafe": str(widest_burning(results)),
        "airSafe": str(
            min(
                row["spacing"]
                for row in results.designs
                if row["spacing"] > widest_burning(results)
            )
        ),
        "shown": str(SHOWN_SPACING),
        "strongRatio": f"{100 * strong / weak:.0f}",
        "leastWorst": f"{100 * least_worst_error(results):.0f}",
        "packsEach": str(results.chance[0]["packs"]),
        "peakTests": str(measured_peak_count()),
        "airOne": share_spreading(
            results, filler="air", cooled=0, failures=1, spacing=SHOWN_SPACING
        ),
        "foamTwo": share_spreading(
            results, filler="foam", cooled=0, failures=2, spacing=SHOWN_SPACING
        ),
        "foamTwoCooled": share_spreading(
            results, filler="foam", cooled=1, failures=2, spacing=SHOWN_SPACING
        ),
        "airBurnsCharge": str(min(c for c in charges if open_pack[f"open {c}"]["burnt"] == CELLS)),
        "noFireCharge": str(next(c for c in charges if open_pack[f"open {c}"]["burnt"] == 0)),
        "groupsRight": str(len([1 for *_, right in results.outcomes if right])),
        "groupsAll": str(len([1 for *_, right in results.outcomes if right is not None])),
        "pairSpacing": f"{jump['spacing']:g}",
        "pairModel": f"{jump['seconds']:.0f}",
        "pairTest": f"{jump['measured_seconds']:.0f}",
        "studyPieces": str(third_fire["nodes"]),
        "finestPieces": str(max(row["nodes"] for row in results.meshes)),
    }


def measured_peak_count():
    source = Path("engine/src/random_pack.cpp").read_text()
    values = re.search(r"peaks = \{(.*?)\};", source, re.S).group(1)
    return len(re.findall(r"\b\d{3}\.\d\b", values))


def page_settings(results):
    """What the page's stations start with, and what its model check compares with."""
    defaults = results.defaults
    foam_pairs = pick(results.together, filler="foam", spacing=SHOWN_SPACING, cooled=0)[0]
    return {
        "opening": {
            "setup": {"filler": 1, "spacing": SHOWN_SPACING, "cooled": 0, "charge": 100},
            "starts": [[13, 15], [8, 10], [1, 8]],
            "pace": 55,
            "hold": 2.5,
        },
        "fire": {"pace": 40, "badPair": [MIDDLE_CELL, MIDDLE_CELL + 2]},
        "pairs": {
            "setup": {"filler": 1, "spacing": SHOWN_SPACING, "cooled": 0},
            "plateHeight": PLATE_HEIGHT,
            "trayHeight": 1000 * defaults["tray_thickness"],
            "cellHeight": 1000 * defaults["height"],
            "smallest": pack_size(
                defaults, smallest_safe_spacing(results.together, "foam", 1), True
            ),
        },
        "check": {
            key: [int(value) for value in foam_pairs[key]] for key in ("first", "second", "burnt")
        },
    }


def main(site_folder, registry_path):
    results = load_results()
    check_claims(results)
    charts = {
        "between": between_chart(results),
        "pairs": pairs_chart(results),
        "air": air_table(results),
        "chance": chance_table(results),
        "charge": charge_table(results),
        "heaters": heaters_table(results),
        "groups": groups_table(results),
        "meshes": meshes_table(results),
    }
    write(
        "battery-thermal-runaway",
        site_folder,
        registry_path,
        numbers_for_text(results),
        charts,
        page_settings(results),
    )


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
