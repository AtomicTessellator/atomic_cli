import pytest

from atomict.infra.distwork.task import SimulationAction
from atomict.simulation import mlrelax
from atomict.simulation.models import MODEL_UMA, MODEL_UMA_MEDIUM, MODEL_UMA_S_1P1


@pytest.fixture
def sent_payloads(monkeypatch):
    payloads = []
    monkeypatch.setattr(mlrelax, "post", lambda path, payload, **kwargs: payloads.append(payload) or {})
    return payloads


def _create(**kwargs):
    mlrelax.create_mlrelaxation("project-1", "geometry-1", SimulationAction.SAVE_DRAFT, **kwargs)


def test_defaults_to_uma_small(sent_payloads):
    _create()

    assert sent_payloads[0]["calculator"] == MODEL_UMA_S_1P1 == 4


@pytest.mark.parametrize("kwargs", [{"model": MODEL_UMA_MEDIUM}, {"calculator": MODEL_UMA_MEDIUM}])
def test_uma_medium_can_be_selected(sent_payloads, kwargs):
    _create(**kwargs)

    assert sent_payloads[0]["calculator"] == 5


def test_model_uma_alias_is_uma_small():
    assert MODEL_UMA == MODEL_UMA_S_1P1
