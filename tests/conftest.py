"""Two groups of tests.

  * maths (default): run on synthetic skies, so they hold for any geometry and need no data file;
  * paper (@pytest.mark.paper): check the paper's numbers on the bundled 2026-10-01 orbit file.
"""

import pytest

import swarm_parallax.demo as demo
import swarm_parallax.scenario as scenario
from synthetic_sky import synthetic_sky


def pytest_generate_tests(metafunc):
    if "sky" in metafunc.fixturenames:
        paper = metafunc.definition.get_closest_marker("paper")
        metafunc.parametrize("sky", ["real"] if paper else [0, 1], indirect=True, scope="module",
                             ids=lambda s: f"sky-{s}")


@pytest.fixture(scope="module", autouse=True)
def sky(request):
    """Swap the ephemeris under every Geometry() in the module, unless the test is marked paper."""
    def clear():
        demo.setup.cache_clear()
        demo.detection_map.cache_clear()
    with pytest.MonkeyPatch.context() as mp:
        clear()
        if request.param != "real":
            eph = synthetic_sky(request.param)
            mp.setattr(scenario, "load_ephemeris", lambda *a, **k: eph)
        yield request.param
    clear()
