"""Run the two packaged stage drawings or inspect them in a Python session."""

import numpy as np

from tensyl import study

for name in ("stage", "sleeve"):
    drawing = study.parse(study.example(name))
    model = study.prepare(drawing)
    print(name, model.base.layout.faces, model.base.layout.volumes)
    solved = study.run(model)
    assert solved.report["status"] == "computed"
    for job, result in solved.objects.items():
        if hasattr(result, "connection"):
            for key in result.model.layout.rings:
                ring = result.connection(key)
                print(key, ring.totals(), ring.at(theta=np.deg2rad([0, 90])))
        else:
            print(job, result.status, result.bracket, result.bound, result.diagnostic)
            for mode in result.modes:
                print(mode.orders, mode.peaks)
