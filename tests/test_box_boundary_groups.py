import pytest

from tensorcad.adapters.box_boundary_groups import classify_faces


def test_box_with_obstacle():
    faces = {
        1: (0, 0, 0, 0, 4, 4),
        2: (6, 0, 0, 6, 4, 4),
        3: (0, 0, 0, 6, 0, 4),
        4: (0, 4, 0, 6, 4, 4),
        5: (0, 0, 0, 6, 4, 0),
        6: (0, 0, 4, 6, 4, 4),
        7: (2, 1, 1, 4, 3, 3),
    }
    expected = {"inlet": [1], "outlet": [2], "farfield": [3, 4, 5, 6], "wall": [7]}
    assert classify_faces(faces, (0, 0, 0), (6, 4, 4), tolerance=1e-6) == expected
    with pytest.raises(ValueError, match="ambiguous"):
        classify_faces({**faces, 8: (0, 1, 1, 2, 2, 2)}, (0, 0, 0), (6, 4, 4), tolerance=1e-6)
    with pytest.raises(ValueError, match="missing"):
        classify_faces({k: v for k, v in faces.items() if k != 7},
                       (0, 0, 0), (6, 4, 4), tolerance=1e-6)
