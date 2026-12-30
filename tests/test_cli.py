from importlib.metadata import version

import numpy as np
import pytest
from iceindex.cli import main


@pytest.mark.parametrize("n", [1, 8])
def test_frames(tmp_path, n):
    pytest.importorskip("genice3")
    if version("genice3") != "3.1.3":
        pytest.skip("pinned client only")
    from genice3.exporter import gromacs
    from genice3.genice import GenIce3
    from genice3.unitcell.ice1h import UnitCell

    target = tmp_path / "config.gro"
    cmd = [str(target), "--rep", "1", "--count", str(n), "--seed", "0", "--compare"]
    main(cmd)
    with pytest.raises(SystemExit):
        main(cmd)
    x = GenIce3(unitcell=UnitCell(), replication_matrix=np.eye(3, dtype=int))
    expected = []
    for i in range(n):
        x.seed = i
        expected.append(gromacs.dumps(x, water_model="tip3p"))
    assert target.read_bytes() == ("".join(expected)).encode("ascii")
    assert list(tmp_path.iterdir()) == [target]


def test_failures(tmp_path, monkeypatch):
    from iceindex import cli

    def broken(_args, stream):
        stream.write(b"oops")
        raise RuntimeError("client failed")

    monkeypatch.setattr(cli, "generate", broken)
    for more in [[], ["--first", "-1"], ["--rep", "100"], ["--seed", str(2**32 - 1)]]:
        with pytest.raises(SystemExit):
            main([str(tmp_path / "x.gro"), "--count", "10", *more])
        assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("n", [7, 8])
def test_cubic_seed_boundary(tmp_path, capsys, n):
    """Compare both sides of the CLI crossover with fresh stock objects."""
    pytest.importorskip("genice3")
    if version("genice3") != "3.1.3":
        pytest.skip("pinned client only")
    from genice3.exporter import gromacs
    from genice3.genice import GenIce3
    from genice3.unitcell.ice1c import UnitCell

    start = 2**32 - 8
    target = tmp_path / "cubic.gro"
    main([str(target), "--ice", "1c", "--rep", "2", "--count", str(n),
          "--seed", str(start), "--water", "tip4p", "--first", "0",
          "--second", "25", "--compare"])
    message = capsys.readouterr().err
    if n == 7:
        assert ", stock," in message
    else:
        assert ", stock," not in message

    expected = []
    for seed in range(start, start + n):
        stock = GenIce3(unitcell=UnitCell(), seed=seed, pol_loop_1=0,
                        pol_loop_2=25, replication_matrix=2 * np.eye(3, dtype=int))
        expected.append(gromacs.dumps(stock, water_model="tip4p"))
    assert target.read_bytes() == "".join(expected).encode("ascii")
