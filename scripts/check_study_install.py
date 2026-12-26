"""Check an installed wheel and its offline viewer using packaged examples."""

import argparse
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import tensyl
from tensyl import study


def check(solver: bool) -> None:
    assert "site-packages" in Path(tensyl.__file__).parts, tensyl.__file__
    with TemporaryDirectory() as tmpdir:
        work = Path(tmpdir)
        section = study.run(study.parse(study.example("section")))
        page = section.write_html(work / "wall.html")
        assert section.report["status"] == "computed" and 'id="data">' in page.read_text()
        assert all(package not in sys.modules for package in ("numba", "polars", "scipy", "jax"))
        stage = study.parse(study.example("stage"))
        sleeve = study.parse(study.example("sleeve"))
        patterned = study.parse(study.example("patterned"))
        assert patterned.parts[2].regions["weld"].count == 6
        if solver:
            wet = study.run(patterned)
            assert wet.report["status"] == "computed"
            assert len(wet.objects["service"].connection("mount").pads()) == 4
            wet.write_html(work / "patterned.html")
            result = study.run(stage, jobs=["service", "bound"])
            assert result.report["status"] == "computed"
            assert sum(p["elements"] for p in result.report["assembly"]["parts"].values()) == 60
            assert result.report["jobs"]["bound"]["bound"] == -50000
            assert study.run(sleeve, jobs="joints").report["status"] == "computed"
            analysis = study.run(study.parse(study.example("tank")), jobs=["service", "vacuum"])
            page = analysis.write_html(work / "tank.html")
            data = json.loads(page.read_text().split('id="data">', 1)[1].split("</script>", 1)[0])
            assert data["report"] == analysis.report
            assert len(data["views"]) == 2 and data["views"][1]["order"] == 5
            assert 0.553 < analysis.objects["vacuum"].factor < 0.555


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", action="store_true")
    check(parser.parse_args().solver)
