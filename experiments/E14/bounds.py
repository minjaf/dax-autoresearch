def remap(x):
    """Map a zero-based coordinate after deleting two intervals and reversing two others."""
    if 85784511 <= x < 85785433 or 85789140 <= x < 85790463:
        return None
    if x < 85784511:
        return x
    if x < 85789140:
        return 85784511 + (85789140 - 1 - x)
    if x < 86073760:
        return 85788218 + (86073760 - 1 - x)
    return x - (85785433 - 85784511) - (85790463 - 85789140)


assert remap(0) == 0
assert remap(85784510) == 85784510
assert remap(85784511) is None
assert remap(85785432) is None
assert remap(85785433) == 85788217
assert remap(85789139) == 85784511
assert remap(85789140) is None
assert remap(85790462) is None
assert remap(85790463) == 86073759 - (85785433 - 85784511) - (85790463 - 85789140)
assert remap(86073759) == 85788218

from atac import project
for position in range(85700000, 86200000):
    assert remap(position)==project(position)[1]
print("Checked all 500,000 coordinate transforms")
