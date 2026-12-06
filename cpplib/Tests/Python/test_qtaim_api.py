import unittest

from test_distance_loading import EXTENSION, _LOAD_EXTENSION, _run_isolated


class QtaimApiTests(unittest.TestCase):
    def test_keywords_and_mesh(self):
        if not EXTENSION.is_file():
            self.skipTest(f"Extension not found: {EXTENSION}")
        script = _LOAD_EXTENSION + """
from concurrent.futures import ThreadPoolExecutor

cell = [7.243, 9.310, 6.756, 90., 90., 90.]
symm = ["x,y,z", "-x+1/2,-y,z+1/2", "-x,y+1/2,-z+1/2", "x+1/2,-y+1/2,-z",
        "-x,-y,-z", "x+1/2,y,-z+1/2", "x,-y+1/2,z+1/2", "-x+1/2,y+1/2,z"]
atoms = [(6,-.06070,.13930,-.00690), (6,-.13770,.04470,.12600),
         (6,.07700,.09580,-.13250), (1,-.10460,.25020,-.01230),
         (1,-.24580,.07810,.22410), (1,.13710,.16810,-.23600)]
for options in ({"h0": .1}, {"threads": 0}, {"final_field_tolerance": .01},
                {"shared_steps": 1}, {"first_stage_beta": float("nan")}):
    try:
        cpplib.CalculateBaderBasins(cell, symm, atoms, **options)
    except ValueError:
        pass
    else:
        raise AssertionError(options)

def calculate(return_mesh):
    return cpplib.CalculateBaderBasins(cell=cell, symm=symm, atoms=atoms,
                                      threads=2, shared_steps=2, return_mesh=return_mesh)

with ThreadPoolExecutor(2) as pool:
    plain, with_mesh = pool.map(calculate, [False, True])
assert plain["mesh"] is None
assert plain["basins"] == with_mesh["basins"]
assert len(plain["basins"]) == 48
assert sorted(row["atom_id"] for row in plain["basins"]) == list(range(48))
assert plain["run"]["independent_representatives"]
assert plain["run"]["shared_representatives"]
assert all(row["integration_status"] == "Success" for row in plain["basins"])
mesh = with_mesh["mesh"]
assert len(mesh["positions"]) == len(mesh["memberships"])
assert mesh["triangles"]
for (a, b, shift), corners in mesh["triangles"]:
    assert 0 <= a < 48 and 0 <= b < 48 and len(shift) == 3
    assert all(0 <= vertex < len(mesh["positions"]) and len(s) == 3 for vertex, s in corners)
"""
        result = _run_isolated(script, extension=EXTENSION, timeout=240)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
