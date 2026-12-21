"""Synthetic checks of the BAO plus broadband-AP mode."""

import json
from pathlib import Path

import numpy as np
import pytest
from test_public_forecast import Background, inputs

from fishhighz import Forecast, parse_survey_ini
from fishhighz.bao_plus_ap import active_names, make_registry
from fishhighz.survey_config import _merge_k_edges

BUNDLED = Path("fishhighz/data/desi2_accuracy.ini")


def bundled_ini(tmp_path, model="", numerical=""):
    """Write the bundled DESI-2 recipe with extra [model] and [numerical] lines.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Temporary directory supplied by pytest.
    model : str, optional
        Extra ``[model]`` lines after ``mode = bao_plus_ap``.
    numerical : str, optional
        Content of an appended ``[numerical]`` section.

    Returns
    -------
    pathlib.Path
        The written INI.
    """
    source = tmp_path / "bao_plus_ap.ini"
    text = BUNDLED.read_text() + "\n[model]\nmode = bao_plus_ap\n" + model
    if numerical:
        text += "\n[numerical]\n" + numerical
    source.write_text(text)
    return source


def synthetic_ini(source, mode, k_min, k_max, k_intervals, extra=""):
    """Rewrite the synthetic two-galaxy INI for one model mode and k grid.

    Parameters
    ----------
    source : pathlib.Path
        Synthetic survey configuration from ``inputs``.
    mode : {"bao_plus_ap", "full_shape", "bao_marginalized"}
        Model mode.
    k_min, k_max : float
        Observed wavenumber limits in h/Mpc.
    k_intervals : int
        Number of linear k intervals.
    extra : str, optional
        Extra ``[numerical]`` lines.

    Returns
    -------
    pathlib.Path
        A new INI next to ``source``.
    """
    text = source.read_text()
    replacements = {
        "full_shape": [
            ("parameterization = ap_at", "parameterization = alpha_iso_phi"),
            (
                "parameter_names = ap, at",
                "parameter_names = alpha_iso_w,phi_w,alpha_iso_s,phi_s,f",
            ),
            ("smooth_scaling = identity", "smooth_scaling = alpha_iso_phi"),
            ("wiggle_scaling = ap_at", "wiggle_scaling = alpha_iso_phi"),
        ],
        "bao_marginalized": [
            ("parameterization = ap_at", "parameterization = alpha_iso_phi"),
            ("parameter_names = ap, at", "parameter_names = alpha_iso, phi"),
            ("wiggle_scaling = ap_at", "wiggle_scaling = alpha_iso_phi"),
        ],
    }
    replacements["bao_plus_ap"] = replacements["full_shape"]
    for before, after in replacements[mode]:
        text = text.replace(before, after)
    text = text.replace("[model]", f"[model]\nmode = {mode}")
    numerical = (
        f"k_min = {k_min!r}\nk_max = {k_max!r}\nk_intervals = {k_intervals}\n" + extra
    )
    if "[numerical]" in text:
        text = text.replace("[numerical]", "[numerical]\n" + numerical)
    else:
        text += "\n[numerical]\n" + numerical
    output = source.with_name(f"{mode}_{k_min}_{k_max}.ini")
    output.write_text(text)
    return output


def strip_numerical(text):
    """Remove the k-grid keys of a synthetic INI so they can be set again.

    Parameters
    ----------
    text : str
        INI content.

    Returns
    -------
    str
        Content without ``k_min``, ``k_max`` and ``k_intervals`` lines.
    """
    return "\n".join(
        line
        for line in text.splitlines()
        if not line.replace(" ", "").startswith(("k_min=", "k_max=", "k_intervals="))
    )


def test_active_names_and_high_k_registry(tmp_path):
    """Full-shape names plus high-k nuisance copies; f only with galaxies."""
    config = parse_survey_ini(bundled_ini(tmp_path))
    assert float(config.numerical["k_max_ap"]) == pytest.approx(0.1)
    names = active_names(config, 1)
    assert names == (
        "alpha_iso_w",
        "phi_w",
        "alpha_iso_s",
        "phi_s",
        "f",
        "b_lya",
        "b_qso",
        "b_lbg",
        "b_lae",
        "beta_lya",
        "b_lya_hk",
        "b_qso_hk",
        "b_lbg_hk",
        "b_lae_hk",
        "beta_lya_hk",
    )
    forest_only = active_names(config, 1, [("lya(qso)", "lya(qso)")])
    assert "f" not in forest_only
    assert forest_only[-2:] == ("b_lya_hk", "beta_lya_hk")

    registry = make_registry(config, Background())
    by_id = {parameter.id: parameter for parameter in registry.parameters}
    for name in ("b_lya", "b_qso", "beta_lya"):
        low, high = by_id[f"{name}_1"], by_id[f"{name}_hk_1"]
        assert high.fiducial == low.fiducial and high.step == low.step
        assert high.role == "nuisance"


@pytest.mark.parametrize(
    ("model", "numerical", "message"),
    [
        ("", "k_max_ap = 0.5\n", "k_min < k_max_ap < k_max"),
        ("", "k_max_ap = 0.005\n", "k_min < k_max_ap < k_max"),
        ("", "k_max_forest_forest = 0.2\n", "single cut k_max_ap"),
        (
            "parameterization = alpha_phi\nparameter_names = "
            "alpha_w,phi_w,alpha_s,phi_s,f\nsmooth_scaling = alpha_phi\n"
            "wiggle_scaling = alpha_phi\n",
            "",
            "alpha_iso_phi",
        ),
    ],
)
def test_invalid_configurations(tmp_path, model, numerical, message):
    """Out-of-range cut, category cuts and the anisotropic basis are rejected."""
    with pytest.raises(ValueError, match=message):
        parse_survey_ini(bundled_ini(tmp_path, model, numerical))


def test_k_max_ap_requires_its_mode(tmp_path):
    """k_max_ap is rejected outside bao_plus_ap."""
    source = tmp_path / "bao.ini"
    source.write_text(
        BUNDLED.read_text()
        + "\n[model]\nmode = bao_marginalized\n[numerical]\nk_max_ap = 0.1\n"
    )
    with pytest.raises(ValueError, match="k_max_ap requires bao_plus_ap"):
        parse_survey_ini(source)


def test_merge_k_edges():
    """Near-coincident cuts replace edges; other cuts are inserted as before."""
    edges = np.linspace(0.01, 0.5, 197)
    assert edges[36] != 0.1 and abs(edges[36] - 0.1) < 1e-15
    merged = _merge_k_edges(edges, [0.1, 0.5])
    assert len(merged) == len(edges) and merged[36] == 0.1
    assert np.all(np.diff(merged) > 1e-3)

    coarse = np.linspace(0.01, 0.2, 129)
    np.testing.assert_array_equal(
        _merge_k_edges(coarse, [0.1, 0.15, 0.2]),
        np.unique(np.concatenate((coarse, [0.1, 0.15, 0.2]))),
    )


def test_fisher_is_low_k_full_shape_plus_high_k_bao(tmp_path):
    """The joint Fisher equals full shape below k_max_ap plus marginalized BAO above.

    Grids of 0.01 h/Mpc intervals coincide in the three modes, so the identity
    holds to rounding.
    """
    source, template, readers = inputs(tmp_path)
    source.write_text(strip_numerical(source.read_text()))

    def run(mode, k_min, k_max, k_intervals, extra=""):
        path = synthetic_ini(source, mode, k_min, k_max, k_intervals, extra)
        forecast = Forecast(
            path, background=Background(), template=template, readers=readers
        )
        return forecast.run(individuals=False).joint[0]

    hybrid = run("bao_plus_ap", 0.01, 0.5, 49, "k_max_ap = 0.1\n")
    low = run("full_shape", 0.01, 0.1, 9)
    high = run("bao_marginalized", 0.1, 0.5, 40)

    ids = list(hybrid.fisher.registry.ids)
    expected = np.zeros((len(ids), len(ids)))
    low_ids = list(low.fisher.registry.ids)
    low_index = [ids.index(pid) for pid in low_ids]
    expected[np.ix_(low_index, low_index)] += low.fisher.data_fisher
    high_map = {"alpha_iso_0": "alpha_iso_w_0", "phi_0": "phi_w_0"}
    high_ids = list(high.fisher.registry.ids)
    high_index = [
        ids.index(high_map.get(pid, pid.replace("_0", "_hk_0"))) for pid in high_ids
    ]
    expected[np.ix_(high_index, high_index)] += high.fisher.data_fisher
    np.testing.assert_allclose(hybrid.fisher.data_fisher, expected, rtol=1e-10, atol=0)
    assert hybrid.target_ids == ("alpha_iso_w_0", "phi_w_0", "phi_s_0")
    assert hybrid.status == "available"


def test_individuals_and_save(tmp_path):
    """Individual spectra are computed and the result schema is written."""
    source, template, readers = inputs(tmp_path)
    source.write_text(strip_numerical(source.read_text()))
    path = synthetic_ini(source, "bao_plus_ap", 0.01, 0.5, 49, "k_max_ap = 0.1\n")
    result = Forecast(
        path, background=Background(), template=template, readers=readers
    ).run()
    assert len(result.individual) == 3
    assert result.joint[0].parameter_ids[-2:] == ("b_qso_hk_0", "b_lbg_hk_0")
    output = result.save(tmp_path / "result")
    settings = json.loads((output / "settings.json").read_text())
    assert settings["schema"] == {"name": "fishhighz-bao-plus-ap-result", "version": 1}
    assert settings["resolved_settings"]["k_max_ap"] == 0.1
    with np.load(output / "results.npz", allow_pickle=False) as arrays:
        assert arrays["record_0003_target_covariance"].shape == (3, 3)


@pytest.mark.parametrize("batch_size", [0, -1, 2.5, True])
def test_invalid_batch_size_is_rejected(tmp_path, batch_size):
    """Non-positive or non-integer batch sizes raise as in the other modes.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Temporary directory supplied by pytest.
    batch_size : object
        Invalid node count per derivative batch.
    """
    source, template, readers = inputs(tmp_path)
    source.write_text(strip_numerical(source.read_text()))
    path = synthetic_ini(source, "bao_plus_ap", 0.01, 0.5, 49, "k_max_ap = 0.1\n")
    forecast = Forecast(
        path, background=Background(), template=template, readers=readers
    )
    with pytest.raises(ValueError, match="batch_size"):
        forecast.run(batch_size=batch_size, individuals=False)


def test_galaxy_free_bin_fixes_growth(tmp_path):
    """A forest-only bin has no f parameter; other bins keep it."""
    source = bundled_ini(tmp_path)
    source.write_text(
        source.read_text().replace(
            "selected = lya(qso)xlya(qso), lya(qso)xqso, qsoxqso",
            "selected = lya(qso)xlya(qso)",
        )
    )
    config = parse_survey_ini(source)
    assert "f" not in active_names(config, 0)
    registry = make_registry(config, Background())
    assert "f_0" not in registry.ids and "f_1" in registry.ids
    assert "b_lya_hk_0" in registry.ids and "beta_lya_hk_0" in registry.ids
