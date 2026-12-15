def quantify(records, regions):
    fragments_by_chrom = {}
    for record in records:
        try:
            chrom, start, end, barcode, _read_support = record
            if not isinstance(start, int) or not isinstance(end, int) or end <= start:
                continue
            fragments_by_chrom.setdefault(chrom, []).append((start, end, barcode))
        except (TypeError, ValueError):
            continue

    result = {}
    for region_id, region in regions.items():
        try:
            chrom, region_start, region_end = region
        except (TypeError, ValueError):
            result[region_id] = (0, 0, 0)
            continue

        if not isinstance(region_start, int) or not isinstance(region_end, int) or region_end <= region_start:
            result[region_id] = (0, 0, 0)
            continue

        count = 0
        barcodes = set()
        insertions = 0
        for start, end, barcode in fragments_by_chrom.get(chrom, ()):
            if start < region_end and end > region_start:
                count += 1
                barcodes.add(barcode)
            if region_start <= start < region_end:
                insertions += 1
            if region_start <= end - 1 < region_end:
                insertions += 1

        result[region_id] = (count, len(barcodes), insertions)
    return result


_test_records = [
    ("chr1", 10, 20, "bc1", 2),
    ("chr1", 20, 25, "bc2", 1),
    ("chr1", 9, 10, "bc3", 1),
    ("chr1", 30, 30, "bad", 1),
]
_test_regions = {
    "empty": ("chr2", 0, 10),
    "left_edge": ("chr1", 10, 20),
    "right_adjacent": ("chr1", 20, 30),
}
assert quantify(_test_records, _test_regions) == {
    "empty": (0, 0, 0),
    "left_edge": (1, 1, 2),
    "right_adjacent": (1, 1, 2),
}
