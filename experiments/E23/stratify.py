


def barcode_expected(barcodes, region, promoter, depths):
    """
    Return (observed overlap, expected overlap, overlap variance).

    Each stratum is defined by an exact depth for depths 0–19, and by
    depth // 5 for depths >= 20. Barcodes are drawn from the supplied
    universe, which must contain only one library.
    """
    universe = set(barcodes)
    region_set = set(region) & universe
    promoter_set = set(promoter) & universe

    observed = len(region_set & promoter_set)
    expected = 0.0
    variance = 0.0

    strata = {}
    for barcode in universe:
        depth = depths[barcode]
        key = depth if depth < 20 else 20 + (depth-20)//5
        strata.setdefault(key, []).append(barcode)

    for members in strata.values():
        n = len(members)
        a = sum(barcode in region_set for barcode in members)
        b = sum(barcode in promoter_set for barcode in members)

        expected += a * b / n
        if n > 1:
            variance += (
                a * b * (n - a) * (n - b)
                / (n * n * (n - 1))
            )

    return observed, expected, variance


# Assert-only tests
assert barcode_expected([], set(), set(), {}) == (0, 0.0, 0.0)
assert barcode_expected(
    {"x"}, {"x"}, {"x"}, {"x": 0}
) == (1, 1.0, 0.0)

observed, expected, variance = barcode_expected(
    {"a", "b", "c", "d"},
    {"a", "b"},
    {"a", "c"},
    {"a": 0, "b": 0, "c": 0, "d": 0},
)
assert observed == 1
assert expected == 1.0
assert variance == 1 / 3

# Depths 0–19 are separate strata; depths >= 20 group by depth // 5.
observed, expected, variance = barcode_expected(
    {"a", "b", "c", "d"},
    {"a", "c"},
    {"a", "b"},
    {"a": 0, "b": 0, "c": 20, "d": 24},
)
assert observed == 1
assert expected == 1.0
assert variance == 0.0

assert barcode_expected({"a","b"},{"a"},{"b"},{"a":4,"b":20})==(0,0,0)
