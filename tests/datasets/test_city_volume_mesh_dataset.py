"""Tests for the city volume mesh dataset wrapper."""

from __future__ import annotations

from contextlib import contextmanager
from unittest.mock import ANY, Mock, patch

import pytest
from pydantic import ValidationError

import dtcc_core.datasets as datasets
from dtcc_core.common.progress import phase_timing
from dtcc_core.datasets import get_dataset
from dtcc_core.datasets.city_volume_mesh import (
    CityVolumeMeshArgs,
    CityVolumeMeshDataset,
    _regular_tet_volume,
)


def test_city_volume_mesh_registered_name():
    assert CityVolumeMeshDataset().name == "city_volume_mesh"


def test_city_volume_mesh_get_dataset():
    ds = get_dataset("city_volume_mesh")
    assert ds is not None
    assert ds.name == "city_volume_mesh"


def test_city_volume_mesh_module_attribute():
    assert hasattr(datasets, "city_volume_mesh")
    assert callable(datasets.city_volume_mesh)


def test_city_volume_mesh_rejects_unknown_arguments():
    with pytest.raises(ValidationError, match="doman_height"):
        CityVolumeMeshArgs(bounds=(0.0, 0.0, 1.0, 1.0), doman_height=95.0)


@patch("dtcc_core.builder.meshing.tetgen._require_tetgen", return_value=None)
@patch("dtcc_core.datasets.city_volume_mesh.prepare_city_from_bounds")
@patch("dtcc_core.datasets.city_volume_mesh.dtcc_core.builder.build_city_volume_mesh")
def test_city_volume_mesh_default_build_returns_volume_mesh(
    mock_build_city_volume_mesh,
    mock_prepare_city_from_bounds,
    mock_require_tetgen,
):
    city = Mock(name="city")
    volume_mesh = Mock(name="volume_mesh")
    mock_prepare_city_from_bounds.return_value = city
    mock_build_city_volume_mesh.return_value = volume_mesh

    dataset = CityVolumeMeshDataset()
    result = dataset.build(CityVolumeMeshArgs(bounds=(0.0, 0.0, 1.0, 1.0)))

    assert result is volume_mesh
    mock_require_tetgen.assert_called_once_with()
    mock_prepare_city_from_bounds.assert_called_once_with(
        ANY,
        raster_cell_size=2.0,
        raster_radius=3.0,
        remove_outliers=True,
        outlier_threshold=3.0,
        flat_ground=False,
        ground_level=None,
        progress=ANY,
    )
    mock_build_city_volume_mesh.assert_called_once_with(
        city,
        lod="lod1",
        lod2_method="catalogue",
        max_mesh_size=25.0,
        top_cap_max_mesh_size=None,
        domain_height=80.0,
        min_mesh_angle=25.0,
        min_building_detail=0.5,
        min_building_area=15.0,
        smoothing=0,
        boundary_face_markers=True,
        repair_boundary_corners=False,
        tetgen_switches={"extra": ""},
        report_mesh_quality=True,
        show_footprints=False,
        footprint_cleaning_plot_block=True,
        mesher=None,
        tetgen_debug_output_dir=None,
        tetgen_debug_output_stem=None,
        tetgen_quality_failure_output_dir=None,
        tetgen_quality_failure_output_stem=None,
        stage_audit=None,
        pipeline_mode="strict",
        max_volume=_regular_tet_volume(25.0),
    )


@patch("dtcc_core.datasets.city_volume_mesh.dtcc_core.builder.build_city_volume_mesh")
def test_city_volume_mesh_build_from_city_forwards_advanced_args(
    mock_build_city_volume_mesh,
):
    city = Mock(name="city")
    volume_mesh = Mock(name="volume_mesh")
    mock_build_city_volume_mesh.return_value = volume_mesh

    dataset = CityVolumeMeshDataset()
    result = dataset.build_from_city(
        city,
        bounds=(0.0, 0.0, 1.0, 1.0),
        lod="lod2",
        lod2_method="ransac",
        max_mesh_size=30.0,
        top_cap_max_mesh_size=45.0,
        domain_height=95.0,
        min_mesh_angle=31.0,
        min_building_detail=1.25,
        min_building_area=19.0,
        boundary_face_markers=False,
        repair_boundary_corners=True,
        max_volume=12.5,
        mesher="dtcc_mesher",
        tetgen_extra="VV",
        tetgen_switches={"preserve_surface": True},
        report_mesh_quality=False,
        stage_audit_enabled=True,
        tetgen_debug_output_dir="/tmp/tetgen",
        tetgen_debug_output_stem="case",
        tetgen_quality_failure_output_dir="/tmp/failure",
        tetgen_quality_failure_output_stem="report",
    )

    assert result is volume_mesh
    kwargs = mock_build_city_volume_mesh.call_args.kwargs
    assert kwargs["lod"] == "lod2"
    assert kwargs["lod2_method"] == "ransac"
    assert kwargs["max_mesh_size"] == 30.0
    assert kwargs["top_cap_max_mesh_size"] == 45.0
    assert kwargs["domain_height"] == 95.0
    assert kwargs["min_mesh_angle"] == 31.0
    assert kwargs["min_building_detail"] == 1.25
    assert kwargs["min_building_area"] == 19.0
    assert kwargs["boundary_face_markers"] is False
    assert kwargs["repair_boundary_corners"] is True
    assert kwargs["mesher"] == "dtcc_mesher"
    assert kwargs["max_volume"] == 12.5
    assert kwargs["tetgen_switches"] == {
        "preserve_surface": True,
        "extra": "VV",
    }
    assert kwargs["report_mesh_quality"] is False
    assert kwargs["tetgen_debug_output_dir"] == "/tmp/tetgen"
    assert kwargs["tetgen_debug_output_stem"] == "case"
    assert kwargs["tetgen_quality_failure_output_dir"] == "/tmp/failure"
    assert kwargs["tetgen_quality_failure_output_stem"] == "report"
    assert isinstance(kwargs["stage_audit"], dict)


@patch("dtcc_core.builder.meshing.tetgen._require_tetgen", return_value=None)
@patch("dtcc_core.datasets.city_volume_mesh.prepare_city_from_bounds")
@patch("dtcc_core.datasets.city_volume_mesh.dtcc_core.builder.build_city_volume_mesh")
def test_city_volume_mesh_flat_ground_is_forwarded_to_shared_preparation(
    mock_build_city_volume_mesh,
    mock_prepare_city_from_bounds,
    mock_require_tetgen,
):
    mock_prepare_city_from_bounds.return_value = Mock(name="city")
    mock_build_city_volume_mesh.return_value = Mock(name="volume_mesh")

    dataset = CityVolumeMeshDataset()
    dataset.build(
        CityVolumeMeshArgs(
            bounds=(0.0, 0.0, 1.0, 1.0),
            flat_ground=True,
            ground_level=21.0,
        )
    )

    helper_kwargs = mock_prepare_city_from_bounds.call_args.kwargs
    assert helper_kwargs["flat_ground"] is True
    assert helper_kwargs["ground_level"] == 21.0


@patch("dtcc_core.builder.meshing.tetgen._require_tetgen", return_value=None)
@patch("dtcc_core.datasets.city_volume_mesh.prepare_city_from_bounds")
@patch("dtcc_core.datasets.city_volume_mesh.dtcc_core.builder.build_city_volume_mesh")
def test_city_volume_mesh_export_returns_bytes(
    mock_build_city_volume_mesh,
    mock_prepare_city_from_bounds,
    mock_require_tetgen,
):
    city = Mock(name="city")
    volume_mesh = Mock(name="volume_mesh")
    mock_prepare_city_from_bounds.return_value = city
    mock_build_city_volume_mesh.return_value = volume_mesh

    dataset = CityVolumeMeshDataset()
    with patch.object(
        dataset, "export_to_bytes", return_value=b"volume-mesh"
    ) as mock_export:
        result = dataset.build(
            CityVolumeMeshArgs(
                bounds=(0.0, 0.0, 1.0, 1.0),
                format="vtu",
            )
        )

    assert result == b"volume-mesh"
    mock_export.assert_called_once_with(volume_mesh, "vtu")


@patch("dtcc_core.datasets.city_volume_mesh.prepare_city_from_bounds")
def test_city_volume_mesh_requires_tetgen_before_preparing_city(
    mock_prepare_city_from_bounds, monkeypatch
):
    from dtcc_core.builder.meshing import tetgen

    import_error = ImportError("TetGen wrapper unavailable")
    monkeypatch.setattr(tetgen, "HAS_TETGEN", False)
    monkeypatch.setattr(tetgen, "_tetgen_import_error", import_error)

    with pytest.raises(ImportError, match="uv sync --extra volume") as exc_info:
        CityVolumeMeshDataset().build(CityVolumeMeshArgs(bounds=(0.0, 0.0, 1.0, 1.0)))

    assert exc_info.value.__cause__ is import_error
    mock_prepare_city_from_bounds.assert_not_called()


def test_city_volume_mesh_context_documents_tetgen_and_boundary_markers():
    dataset = CityVolumeMeshDataset()
    context = dataset.create_context(
        dataset.validate(
            {
                "bounds": (0.0, 0.0, 1.0, 1.0),
                "format": "xdmf",
                "domain_height": 95.0,
                "boundary_face_markers": True,
                "tetgen_extra": "VV",
                "stage_audit_enabled": True,
            }
        )
    )
    manifest = context.manifest()

    provider_roles = {
        provider["name"]: provider["role"] for provider in manifest.metadata.provider
    }
    assert provider_roles == {
        "Lantmäteriet": "source_provider",
        "DTCC Platform": "processor",
        "TetGen": "tetrahedral_meshing_backend",
    }
    assert manifest.metadata.lod == "lod1"
    assert "tetrahedral_mesh" in manifest.metadata.data_types
    assert "xdmf" in manifest.metadata.formats
    assert {item["name"] for item in manifest.provenance.derived_from} == {
        "point_cloud",
        "building_footprints",
    }
    assert any("Run TetGen" in step for step in manifest.provenance.processing_steps)
    assert any(
        "boundary face markers" in step for step in manifest.provenance.processing_steps
    )
    assert manifest.presentation.headline == "Tetrahedral City Volume Mesh"
    assert manifest.presentation.legend["title"] == "Volume mesh boundaries"
    labels = {entry["label"] for entry in manifest.presentation.legend["entries"]}
    assert {"-1 ground", "-2 top", "Tetrahedron"} <= labels
    marker_convention = manifest.presentation.view_hints["boundary_marker_convention"]
    assert marker_convention["ground"] == -1
    assert marker_convention["north_ymax"] == -6
    assert any("TetGen" in warning for warning in manifest.presentation.warnings)
    assert any(
        "Boundary markers" in warning for warning in manifest.presentation.warnings
    )
    assert manifest.presentation.limitations
    assert manifest.request.parameters["domain_height"] == 95.0
    assert manifest.request.parameters["tetgen_extra"] == "VV"


@pytest.mark.parametrize("enabled", [False, True])
@pytest.mark.parametrize("entry", ["dataset", "city"])
def test_repair_request_forwarding_context_and_identity(monkeypatch, enabled, entry):
    import numpy as np

    from dtcc_core.model import City, VolumeMesh

    calls = []

    def build(city, **kwargs):
        calls.append(kwargs)
        mesh = VolumeMesh(
            vertices=np.zeros((5, 3)), cells=np.zeros((4, 4), dtype=np.int64)
        )
        if enabled:
            mesh.boundary_corner_repair = {
                "operation": "repair_boundary_corners",
                "requested": True,
                "detected_corners": 4,
                "repaired_corners": 4,
                "detected_parent_cells": 1,
                "repaired_parent_cells": 1,
                "num_vertices": 5,
                "num_cells": 4,
            }
        return mesh

    monkeypatch.setattr("dtcc_core.builder.build_city_volume_mesh", build)
    monkeypatch.setattr(
        "dtcc_core.builder.meshing.tetgen._require_tetgen", lambda: None
    )
    from importlib import import_module

    module = import_module("dtcc_core.datasets.city_volume_mesh")
    monkeypatch.setattr(module, "prepare_city_from_bounds", lambda *a, **kw: City())
    dataset = CityVolumeMeshDataset()
    kwargs = dict(
        bounds=[0, 0, 10, 10], repair_boundary_corners=enabled, max_volume=12.5
    )
    result = (
        dataset(**kwargs)
        if entry == "dataset"
        else dataset.build_from_city(City(), **kwargs)
    )
    assert len(calls) == 1
    assert calls[0]["repair_boundary_corners"] is enabled
    if entry == "city":
        assert result.dataset_context is None
        assert hasattr(result, "boundary_corner_repair") is enabled
        return
    context = result.dataset_context
    assert context.request.parameters["repair_boundary_corners"] is enabled
    assert context.request.parameters["max_volume"] == 12.5
    records = [
        step
        for step in context.provenance.processing_steps
        if isinstance(step, dict) and step.get("operation") == "repair_boundary_corners"
    ]
    if enabled:
        assert len(records) == 1
        assert records[0]["num_cells"] == result.num_cells
        assert records[0]["requested"] is True
    else:
        assert records == []
    other = dataset.create_context(
        dataset.validate({**kwargs, "repair_boundary_corners": not enabled})
    )
    assert context.request.model_dump_json() != other.request.model_dump_json()
    schema = dataset.show_options()["properties"]["repair_boundary_corners"]
    assert schema["type"] == "boolean" and schema["default"] is False


@pytest.mark.parametrize("enabled", [False, True])
def test_repair_export_sidecar_is_result_aware_and_builds_once(
    monkeypatch, tmp_path, enabled
):
    from dtcc_core.model import City, VolumeMesh

    dataset = CityVolumeMeshDataset()
    city = City()
    mesh = VolumeMesh()
    if enabled:
        mesh.boundary_corner_repair = {
            "operation": "repair_boundary_corners",
            "requested": True,
            "num_cells": 4,
            "boundary_markers": [-1],
        }
    monkeypatch.setattr(
        "dtcc_core.builder.meshing.tetgen._require_tetgen", lambda: None
    )
    build = Mock(return_value=mesh)
    monkeypatch.setattr(dataset, "_build_mesh_from_city", build)
    phases = []

    @contextmanager
    def capture_phase(name):
        phases.append(name)
        try:
            yield
        finally:
            phases.pop()

    def serialize(mesh_to_export, export_format):
        assert phases == ["export"]
        return b"mesh"

    export = Mock(side_effect=serialize)
    monkeypatch.setattr(dataset, "export_to_bytes", export)
    path = tmp_path / "mesh.vtu"
    with (
        phase_timing(capture_phase),
        patch(
            "dtcc_core.datasets.city_volume_mesh.prepare_city_from_bounds",
            return_value=city,
        ),
    ):
        result = dataset.export(
            path, bounds=[0, 0, 10, 10], repair_boundary_corners=enabled
        )

    assert path.read_bytes() == b"mesh"
    build.assert_called_once()
    assert build.call_args.args[0] is city
    assert build.call_args.args[1].repair_boundary_corners is enabled
    export.assert_called_once_with(mesh, "vtu")
    if enabled:
        mesh.boundary_corner_repair["boundary_markers"].append(2)
        assert mesh.dataset_context.provenance.processing_steps[-1][
            "boundary_markers"
        ] == [-1]
    context = result.manifest["dataset_context"]
    assert context["request"]["parameters"]["format"] == "vtu"
    assert context["request"]["parameters"]["repair_boundary_corners"] is enabled
    records = [
        step
        for step in context["provenance"]["processing_steps"]
        if isinstance(step, dict) and step.get("operation") == "repair_boundary_corners"
    ]
    if enabled:
        assert len(records) == 1 and records[0]["num_cells"] == 4
    else:
        assert records == []


@pytest.mark.parametrize("value", [None, 2, "maybe"])
def test_repair_flag_rejects_invalid_boolean(value):
    with pytest.raises(ValidationError):
        CityVolumeMeshArgs(bounds=[0, 0, 10, 10], repair_boundary_corners=value)


@pytest.mark.parametrize(
    "value,expected", [(1, True), (0, False), ("true", True), ("false", False)]
)
def test_repair_flag_uses_dataset_boolean_coercion(value, expected):
    args = CityVolumeMeshArgs(
        bounds=[0, 0, 10, 10], repair_boundary_corners=value, remove_outliers=value
    )
    assert args.repair_boundary_corners is expected
    assert args.remove_outliers is expected


def test_city_dataset_inherits_context_attachment_after_preparation(monkeypatch):
    from dtcc_core.datasets.dataset import DatasetDescriptor
    from dtcc_core.model import VolumeMesh

    assert CityVolumeMeshDataset.__call__ is DatasetDescriptor.__call__
    dataset = CityVolumeMeshDataset()
    built, prepared = VolumeMesh(), VolumeMesh()
    prepared.boundary_corner_repair = {
        "operation": "repair_boundary_corners",
        "requested": True,
        "num_cells": 12,
    }
    build = Mock(return_value=built)
    prepare = Mock(return_value=prepared)
    context = Mock(wraps=dataset.create_context)
    monkeypatch.setattr(dataset, "build", build)
    monkeypatch.setattr(dataset, "prepare_result", prepare)
    monkeypatch.setattr(dataset, "create_context", context)
    result = dataset(bounds=[0, 0, 10, 10], repair_boundary_corners=True)
    assert result is prepared
    build.assert_called_once()
    args = build.call_args.args[0]
    prepare.assert_called_once_with(built, args)
    context.assert_called_once_with(args)
    assert result.dataset_context.request.parameters["repair_boundary_corners"] is True
    assert result.provenance.processing_steps[-1]["num_cells"] == 12
    assert built.dataset_context is None


def test_city_dataset_keeps_byte_results_unchanged(monkeypatch):
    dataset = CityVolumeMeshDataset()
    monkeypatch.setattr(dataset, "build", Mock(return_value=b"volume-mesh"))
    assert dataset(bounds=[0, 0, 10, 10], format="vtu") == b"volume-mesh"


@pytest.mark.parametrize("enabled", [False, True])
def test_direct_city_build_preserves_native_mesh_contract(monkeypatch, enabled):
    import numpy as np

    from dtcc_core.model import City, VolumeMesh

    dataset = CityVolumeMeshDataset()
    mesh = VolumeMesh(
        vertices=np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        ),
        cells=np.array([[0, 1, 2, 3]]),
    )
    if enabled:
        mesh = mesh.repair_boundary_corners()
    build = Mock(return_value=mesh)
    monkeypatch.setattr("dtcc_core.builder.build_city_volume_mesh", build)
    result = dataset.build_from_city(
        City(), bounds=[1, 2, 3, 4], repair_boundary_corners=enabled
    )
    assert result is mesh
    assert result.dataset_context is None
    assert result.to_cpp() is not None
    assert build.call_args.kwargs["max_mesh_size"] == 25.0
    assert build.call_args.kwargs["domain_height"] == 80.0
    assert build.call_args.kwargs["repair_boundary_corners"] is enabled
    if enabled:
        assert result.boundary_corner_repair["repaired_parent_cells"] == 1


def test_direct_city_wrapper_preserves_builder_result_frame(monkeypatch):
    from dtcc_core import BoxMesh
    from dtcc_core.model import City, VolumeMesh

    city = City()
    city.transform.srs = "EPSG:32632"
    mesh = BoxMesh(1, 1, 1)
    mesh.transform.srs = city.transform.srs
    build = Mock(return_value=mesh)
    monkeypatch.setattr("dtcc_core.builder.build_city_volume_mesh", build)
    result = CityVolumeMeshDataset().build_from_city(city, bounds=[1, 2, 3, 4])
    assert result.dataset_context is None
    assert result.transform.srs == city.transform.srs
    assert build.call_args.args[0] is city
    restored = VolumeMesh()
    restored.from_proto(result.to_proto())
    assert restored.transform.srs == city.transform.srs
    assert restored.dataset_context is None


def _single_tet_mesh():
    import numpy as np

    from dtcc_core.model import VolumeMesh

    return VolumeMesh(
        vertices=np.array(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        ),
        cells=np.array([[0, 1, 2, 3]], dtype=np.int64),
    )


def _patch_volume_mesh_build(monkeypatch, dataset, mesh):
    from importlib import import_module

    from dtcc_core.model import City

    monkeypatch.setattr(
        "dtcc_core.builder.meshing.tetgen._require_tetgen", lambda: None
    )
    module = import_module("dtcc_core.datasets.city_volume_mesh")
    monkeypatch.setattr(
        module, "prepare_city_from_bounds", lambda *args, **kwargs: City()
    )
    build = Mock(return_value=mesh)
    monkeypatch.setattr(dataset, "_build_mesh_from_city", build)
    return build


def test_xdmf_export_writes_the_h5_file_the_xdmf_refers_to(monkeypatch, tmp_path):
    import xml.etree.ElementTree as ET

    import h5py
    import numpy as np

    from dtcc_core import io

    dataset = CityVolumeMeshDataset()
    mesh = _single_tet_mesh()
    build = _patch_volume_mesh_build(monkeypatch, dataset, mesh)
    out_dir = tmp_path / "out"
    path = out_dir / "mesh.xdmf"

    result = dataset.export(path, bounds=[0, 0, 10, 10])

    build.assert_called_once()
    assert result.format == "xdmf"
    assert result.files == (path, out_dir / "mesh.h5")
    assert sorted(item.name for item in out_dir.iterdir()) == [
        "mesh.h5",
        "mesh.manifest.json",
        "mesh.xdmf",
    ]
    references = [
        item.text.strip()
        for item in ET.parse(path).iter("DataItem")
        if item.get("Format") == "HDF"
    ]
    assert references
    for reference in references:
        filename, dataset_path = reference.split(":", 1)
        h5_path = out_dir / filename
        assert h5_path.is_file(), reference
        with h5py.File(h5_path, "r") as h5_file:
            assert dataset_path in h5_file, reference

    loaded = io.load_volume_mesh(path)
    np.testing.assert_allclose(loaded.vertices, mesh.vertices)
    np.testing.assert_array_equal(loaded.cells, mesh.cells)
    context = result.manifest["dataset_context"]
    assert context["request"]["parameters"]["format"] == "xdmf"
    assert result.manifest["file"] == "mesh.xdmf"


@pytest.mark.parametrize("entry", ["dataset", "city"])
def test_xdmf_bytes_request_is_rejected_before_building(monkeypatch, entry):
    from dtcc_core.model import City

    dataset = CityVolumeMeshDataset()
    build = _patch_volume_mesh_build(monkeypatch, dataset, _single_tet_mesh())

    with pytest.raises(ValueError, match="more than one file.*export\\(path\\)"):
        if entry == "dataset":
            dataset(bounds=[0, 0, 10, 10], format="xdmf")
        else:
            dataset.build_from_city(City(), bounds=[0, 0, 10, 10], format="xdmf")

    build.assert_not_called()


def test_any_dataset_rejects_a_multi_file_bytes_request_before_building():
    from dtcc_core.datasets import DatasetBaseArgs, DatasetDescriptor

    class _XdmfArgs(DatasetBaseArgs):
        format: str | None = None

    built = []

    class _XdmfDataset(DatasetDescriptor, register=False):
        name = "xdmf_fixture"
        ArgsModel = _XdmfArgs
        multi_file_formats = ("xdmf",)

        def build(self, args):
            built.append(args)
            return b"<Xdmf/>"

    dataset = _XdmfDataset()

    with pytest.raises(ValueError, match="more than one file.*export\\(path\\)"):
        dataset(bounds=[0, 0, 10, 10], format="XDMF")

    assert built == []


@pytest.mark.parametrize("filename", ["mesh.dat", "mesh.XDMF"])
def test_xdmf_export_rejects_a_path_without_the_xdmf_suffix(
    monkeypatch, tmp_path, filename
):
    dataset = CityVolumeMeshDataset()
    build = _patch_volume_mesh_build(monkeypatch, dataset, _single_tet_mesh())

    with pytest.raises(ValueError, match="must end in .xdmf"):
        dataset.export(tmp_path / filename, format="xdmf", bounds=[0, 0, 10, 10])

    build.assert_not_called()
    assert list(tmp_path.iterdir()) == []
