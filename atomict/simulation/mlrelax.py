from typing import Optional, Union

from atomict.api import get, post
from atomict.infra.distwork.task import SimulationAction
from atomict.simulation.models import MODEL_UMA_S_1P1

COMPUTATION_TYPE_RELAXATION = 0
COMPUTATION_TYPE_SINGLE_POINT = 1


def get_mlrelax(id: str, *, api_root: Optional[str] = None, token: Optional[str] = None, **params):
    """
    Get MLRelaxation

    Args:
        id: str - The ID of the MLRelaxation
        api_root: str - Optional API root URL (defaults to AT_SERVER env var)
        token: str - Optional API token (defaults to AT_TOKEN env var)
        **params: Additional GET parameters to pass to the API
    """
    query_string = '&'.join(f"{k}={v}" for k, v in params.items())
    base_url = f"api/mlrelax/{id}/"
    url = f"{base_url}?{query_string}" if query_string else base_url
    result = get(url, api_root=api_root, token=token)
    return result


def associate_user_upload_with_mlrelaxation(
    user_upload_id: str,
    mlrelax_id: str,
    *,
    api_root: Optional[str] = None,
    token: Optional[str] = None,
):
    """
    Associate a user upload with a MLRelaxation
    """
    result = post(
        "api/mlrelax-file/",
        payload={"user_upload_id": user_upload_id, "mlrelax_id": mlrelax_id},
        api_root=api_root,
        token=token,
    )
    return result


def create_mlrelaxation(  # noqa: PLR0913
    project_id: str,
    source_geometry_id: str,
    action: SimulationAction,
    name: Optional[str] = None,
    description: Optional[str] = None,
    computation_type: int = COMPUTATION_TYPE_RELAXATION,
    f_max: Optional[float] = None,
    model: int = MODEL_UMA_S_1P1,
    calculator: Union[int, None] = None,
    extra_simulation_kwargs: Optional[dict] = None,
    *,
    api_root: Optional[str] = None,
    token: Optional[str] = None,
):
    """
    Create a MLRelaxation
    """

    if action not in [SimulationAction.SAVE_DRAFT, SimulationAction.LAUNCH]:
        raise ValueError("Action must be 'SimulationAction.SAVE_DRAFT' or 'SimulationAction.LAUNCH'")

    if computation_type not in [
        COMPUTATION_TYPE_RELAXATION,
        COMPUTATION_TYPE_SINGLE_POINT,
    ]:
        raise ValueError(
            "Invalid computation type. Please use atomict.simulation.mlrelax.COMPUTATION_TYPE_RELAXATION or atomict.simulation.mlrelax.COMPUTATION_TYPE_SINGLE_POINT."
        )

    payload = {
        "project": project_id,
        "source_geometry_id": source_geometry_id,
        "action": action,
        "name": name,
        "description": description,
        "computation_type": computation_type,
        "f_max": f_max,
    }

    # backwards compat - accept 'model' param but always send 'calculator' to API
    # (model field was renamed to calculator in the backend)
    if calculator is not None:
        payload["calculator"] = calculator
    else:
        payload["calculator"] = model

    if extra_simulation_kwargs:
        payload.update(extra_simulation_kwargs)

    result = post("api/mlrelax/", payload, api_root=api_root, token=token)
    return result


def get_mlrelax_files(mlrelax_id: str, *, api_root: Optional[str] = None, token: Optional[str] = None):
    """
    Get the files associated with a MLRelaxation
    """
    result = get(f"api/mlrelax-file/?mlrelax__id={mlrelax_id}", api_root=api_root, token=token)
    return result
