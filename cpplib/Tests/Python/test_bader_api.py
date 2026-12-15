import importlib.util
import pathlib
import shutil
import tempfile
import unittest

from test_distance_loading import EXTENSION, _LOAD_EXTENSION, _run_isolated


class BaderApiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EXTENSION.is_file():
            raise unittest.SkipTest(f"Extension not found: {EXTENSION}")

    def test_invalid_arguments_preserve_python_exceptions(self):
        script = _LOAD_EXTENSION + r"""
cell = [4., 4., 4., 90., 90., 90.]
symm = ['x,y,z']
atoms = [(1, .25, .25, .25)]
cases = [(), (cell, symm, atoms), (cell, symm, atoms, 6., 0),
         (None, symm, atoms, 6.), ([4.], symm, atoms, 6.),
         (cell, None, atoms, 6.), (cell, [None], atoms, 6.),
         (cell, ['x'], atoms, 6.), (cell, ['x,y,1/0'], atoms, 6.),
         (cell, ['x,y,\ud800'], atoms, 6.),
         (cell, ['x,y,999999999999'], atoms, 6.),
         (cell, ['x,y,z\x00junk'], atoms, 6.),
         (cell, symm, None, 6.), (cell, symm, [], 6.),
         (cell, symm, [(1,)], 6.), (cell, symm, [[1, 0, 0, 0]], 6.),
         (cell, symm, [(0, 0, 0, 0)], 6.),
         (cell, symm, [(119, 0, 0, 0)], 6.),
         (cell, symm, [(1 << 200, 0, 0, 0)], 6.),
         (cell, symm, [(1, 'x', 0, 0)], 6.),
         (cell, symm, [(1, float('nan'), 0, 0)], 6.),
         (cell, symm, atoms, float('nan')),
         (cell, symm, atoms, float('inf')), (cell, symm, atoms, 0.),
         ([0.,4.,4.,90.,90.,90.], symm, atoms, 6.),
         ([4.,4.,4.,10.,10.,170.], symm, atoms, 6.)]
for arguments in cases:
    try:
        cpplib.FindCP(*arguments)
    except (TypeError, ValueError, OverflowError, UnicodeError):
        pass
    else:
        raise AssertionError(repr(arguments))
print('validated', len(cases))
"""
        result = _run_isolated(script, extension=EXTENSION)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn('validated', result.stdout)

    def test_density_loading_errors_are_exceptions(self):
        for content in (None, '', '1\n1 .1 1 0\n', '1\n1 0 1 1\n2\n',
                        '1\n1 .1 1 1\nnan\n', '-1\n'):
            with self.subTest(content=content), tempfile.TemporaryDirectory() as tmp:
                root = pathlib.Path(tmp)
                target = root / EXTENSION.name
                shutil.copy2(EXTENSION, target)
                if content is not None:
                    (root / 'ED.txt').write_text(content)
                script = _LOAD_EXTENSION + """
try:
    cpplib.FindCP([4.,4.,4.,90.,90.,90.], ['x,y,z'], [(1,.25,.25,.25)], 6.)
except RuntimeError as error:
    assert any(state in str(error) for state in ('FILE_NOT_FOUND', 'BAD_SIZE', 'BAD_CONTENT')), str(error)
else:
    raise AssertionError('invalid density accepted')
"""
                result = _run_isolated(script, extension=target, cwd=root)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_findcp_valid_crystal(self):
        with tempfile.TemporaryDirectory() as tmp:
            script = _LOAD_EXTENSION + """
cpplib.FindCP([4.,4.,4.,90.,90.,90.], ['x,y,z'], [(1,.25,.25,.25)], 6.)
assert pathlib.Path('CPs.pdb').is_file()
assert pathlib.Path('paths.pdb').is_file()
del cpplib.__file__
cpplib.FindCP([4.,4.,4.,90.,90.,90.], ['x,y,z'], [(1,.25,.25,.25)], 6.)
print('FindCP OK')
"""
            result = _run_isolated(script, extension=EXTENSION, cwd=tmp, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            self.assertIn('FindCP OK', result.stdout)


    def test_findcp_threads_validation_and_output_errors(self):
        script = _LOAD_EXTENSION + r"""
cell = [4.,4.,4.,90.,90.,90.]
symm = ['x,y,z']
atoms = [(1,.25,.25,.25)]
for threads, error in ((0, ValueError), (-1, ValueError), (1.5, TypeError), (1 << 200, OverflowError)):
    try:
        cpplib.FindCP(cell,symm,atoms,6.,threads=threads)
    except error:
        pass
    else:
        raise AssertionError(threads)
try:
    cpplib.FindCP(cell,symm,atoms,6.,unknown=2)
except TypeError:
    pass
else:
    raise AssertionError("unknown keyword accepted")
pathlib.Path('paths.pdb').mkdir()
try:
    cpplib.FindCP(cell,symm,atoms,6.,threads=2)
except RuntimeError as error:
    assert 'paths.pdb' in str(error), str(error)
else:
    raise AssertionError("failed output write was ignored")
"""
        with tempfile.TemporaryDirectory() as tmp:
            result = _run_isolated(script, extension=EXTENSION, cwd=tmp, timeout=60)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_findcp_thread_determinism(self):
        # The benzene crystal is expanded by all eight symmetry operations.
        script = _LOAD_EXTENSION + r"""
cell = [7.243,9.310,6.756,90.,90.,90.]
symm = ["x,y,z","-x+1/2,-y,z+1/2","-x,y+1/2,-z+1/2","x+1/2,-y+1/2,-z",
        "-x,-y,-z","x+1/2,y,-z+1/2","x,-y+1/2,z+1/2","-x+1/2,y+1/2,z"]
atoms = [(6,-.06070,.13930,-.00690),(6,-.13770,.04470,.12600),
         (6,.07700,.09580,-.13250),(1,-.10460,.25020,-.01230),
         (1,-.24580,.07810,.22410),(1,.13710,.16810,-.23600)]
root = pathlib.Path.cwd()
expected = None
for label, threads in [('legacy',None),('one',1),('two',2),('four',4),('eight',8),('repeat',4),('keywords',2)]:
    folder = root / label
    folder.mkdir()
    os.chdir(folder)
    args = (cell,symm,atoms,6.)
    if label == 'keywords':
        value = cpplib.FindCP(cell=cell,symm=symm,atoms=atoms,cutoff=6.,threads=threads)
    else:
        value = cpplib.FindCP(*args) if threads is None else cpplib.FindCP(*args,threads=threads)
    assert value is None
    actual = tuple(pathlib.Path(p).read_bytes() for p in ('CPs.pdb','paths.pdb'))
    if expected is None:
        expected = actual
        assert actual[1].count(b'TER\n') >= 128
    else:
        assert actual == expected, label
    os.chdir(root)
"""
        with tempfile.TemporaryDirectory() as tmp:
            result = _run_isolated(script, extension=EXTENSION, cwd=tmp, timeout=180)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


    def test_voronoi_conversion_allocation_failures(self):
        if importlib.util.find_spec("_testcapi") is None:
            self.skipTest("CPython allocation-failure hooks are not installed")
        script = _LOAD_EXTENSION + """
import _testcapi
arguments = ([4.,4.,4.,90.,90.,90.], ['x,y,z'], [(1,.25,.25,.25)], [1], 6.)
# Warm up C++ and Python caches before installing one-allocation failure hooks.
cpplib.VoronoiCalculation(*arguments)
failures = 0
for index in range(1, 200):
    _testcapi.set_nomemory(index, index + 1)
    try:
        cpplib.VoronoiCalculation(*arguments)
    except MemoryError:
        failures += 1
    finally:
        _testcapi.remove_mem_hooks()
assert failures > 0
assert cpplib.VoronoiCalculation(*arguments)['voronoi_cells']
print('allocation paths checked')
"""
        result = _run_isolated(script, extension=EXTENSION, timeout=60)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_voronoi_uses_asymmetric_selection_and_fractional_geometry(self):
        script = _LOAD_EXTENSION + """
from math import isclose

cell = [4., 6., 8., 90., 90., 90.]
symm = ['x,y,z', '-x,-y,-z']
atoms = [(1, 0., 0., 0.), (1, 0., 0., 0.), (1, .25, .25, .25)]
result = cpplib.VoronoiCalculation(cell, symm, atoms, [False, False, True], 12.)
sites = result['unit_cell']
geometry = result['voronoi_cells']
assert [(site['index'], site['symmref']) for site in sites] == [(0, 0), (2, 0), (2, 1)]
assert [i for i, polyhedron in enumerate(geometry['polyhedra'])
        if polyhedron['vertices']] == [1]
assert all(isclose(value, .25) for value in geometry['polyhedra'][1]['center'])

# ChemPack looks up both sets of vertex IDs in this same vertex list.
vertices = geometry['vertices']
polyhedron = geometry['polyhedra'][1]
assert all(isinstance(index, int) and 0 <= index < len(vertices)
           for index in polyhedron['vertices'])
assert all(abs(vertices[index][axis] - .25) <= .5 + 1e-8
           for index in polyhedron['vertices'] for axis in range(3))
faces = [geometry['polygons'][index] for index in polyhedron['polygons']]
assert faces
assert any(any(face['shift']) for face in faces)
for face in faces:
    assert set(face['vertices']) <= set(polyhedron['vertices'])
    assert len(face['shift']) == 3 and all(value in (-1, 0, 1) for value in face['shift'])
"""
        result = _run_isolated(script, extension=EXTENSION)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_voronoi_cutoff_faces_have_no_neighbor(self):
        script = _LOAD_EXTENSION + """
from math import isclose
cell = [10., 10., 10., 90., 90., 90.]
atoms = [(1, .2, .2, .2), (1, .7, .7, .7)]
geometry = cpplib.VoronoiCalculation(cell, ['x,y,z'], atoms, [False, True], 1.)['voronoi_cells']
polyhedron = geometry['polyhedra'][1]
assert isclose(polyhedron['volume'], 8.)
faces = [geometry['polygons'][index] for index in polyhedron['polygons']]
assert len(faces) == 6
assert all(face['atoms'] == [1, None] and face['shift'] == (0, 0, 0) for face in faces)
"""
        result = _run_isolated(script, extension=EXTENSION)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
