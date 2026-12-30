import logging
import os

import numpy as np
import pytest
from iceindex import Index, Molecules
from iceindex.molecules import prototypes


@pytest.mark.parametrize("r", [1, 2])
def test_prototypes(r):
    if r == 2 and os.environ.get("ICE_LARGE") != "1":
        pytest.skip("set ICE_LARGE=1")
    box = Index(r)
    states = list(prototypes(box))
    assert len({box.rank(s) for s in states}) == 6
    assert box.winding(states).shape == (6, 3)


@pytest.mark.parametrize("r", [1, 2])
def test_export(r, caplog):
    if r == 2 and os.environ.get("ICE_LARGE") != "1":
        pytest.skip("set ICE_LARGE=1")
    pytest.importorskip("genice3")
    from genice3.exporter import gromacs, parse_water_model_option

    caplog.set_level(logging.ERROR)
    box = Index(r)
    sample = box.sample(5, seed=918)
    refs = [box.genice3(s) for s in sample]
    for name in ["3site", "tip3p", "tip4p", "tip4p2005", "spce"]:
        w = Molecules(box, name)
        assert w.water_model == name
        assert np.array_equal(w.cell, refs[0].cell)
        assert np.allclose(w.positions(sample)[0], w.positions(sample[0]))
        assert w.gro(sample[0]) == next(w.frames(sample))
        model = parse_water_model_option(name)
        for g, blob, sites in zip(
            refs, w.frames(sample), w.positions(sample), strict=True
        ):
            assert blob == gromacs.dumps(g, water_model=name)
            expected = np.stack(
                [water.sites for water in g.water_molecules(model).values()]
            )
            np.testing.assert_allclose(sites, expected, rtol=0, atol=2e-15)
        bad = sample[0].copy()
        bad[0] = ~bad[0]
        with pytest.raises(ValueError):
            w.gro(bad)
        with pytest.raises(ValueError):
            w.positions(bad)
        with pytest.raises(ValueError):
            w.gro(sample)
    with pytest.raises(ValueError):
        Molecules(box, "unknown")
