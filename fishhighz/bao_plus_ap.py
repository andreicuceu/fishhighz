"""BAO plus broadband AP: full Kaiser model below k_max_ap, BAO information above.

Each redshift bin uses the full-shape Kaiser model in the isotropic dilation basis
(separate wiggle and smooth ``alpha_iso, phi``, galaxy growth rate ``f``, tracer
biases and one Lyα ``beta``). Observed nodes with ``k < k_max_ap`` contribute the
complete model. Nodes with ``k_max_ap <= k < k_max`` contribute only BAO
information: the smooth dilations and ``f`` are held at their fiducial values,
and the bias and beta derivatives belong to separate high-k nuisance parameters
(``<name>_hk``), so the high-k broadband amplitude does not constrain the low-k
nuisances. All selected spectra keep their joint fiducial covariance at every
node. The reported targets are ``alpha_iso_w``, ``phi_w`` and ``phi_s``;
``alpha_iso_s``, ``f`` and all nuisances are marginalized.
"""

import numpy as np

from . import full_shape
from .bao_marginalized import reported_constraint
from .parameters import Parameter, ParameterRegistry

REPORTED_TARGETS = ("alpha_iso_w", "phi_w", "phi_s")
SMOOTH = ("alpha_iso_s", "phi_s")
HIGH_K = "_hk"


def _is_nuisance(name):
    """Whether a bin-local base name is a tracer bias or the Lyα beta.

    Parameters
    ----------
    name : str
        Base parameter name without bin suffix.

    Returns
    -------
    bool
        True for ``b_<tracer>`` and ``beta_lya``; False for their high-k copies.
    """
    if name.endswith(HIGH_K):
        return False
    return name.startswith("b_") or name == "beta_lya"


def active_names(config, index, pairs=None):
    """Active low-k parameters and high-k nuisance copies of a selection.

    Parameters
    ----------
    config : SurveyConfig
        Parsed native survey configuration.
    index : int
        Zero-based redshift-bin index.
    pairs : sequence of tuple of str or None, optional
        Selected field-ID pairs; None uses the configured selection.

    Returns
    -------
    names : tuple of str
        Full-shape targets and nuisances of the selected tracers, followed by
        the high-k copies of the nuisances. ``f`` is removed when no selected
        spectrum contains a galaxy field, since it enters only galaxy Kaiser
        factors.
    """
    pairs = config.bins[index].selected_pairs if pairs is None else pairs
    names = full_shape.active_names(config, index, pairs)
    ids = {name for pair in pairs for name in pair}
    if not any(
        item.observed.kind == "galaxy"
        for item in config.fields
        if item.observed.id in ids
    ):
        names = tuple(name for name in names if name != "f")
    return names + tuple(name + HIGH_K for name in names if _is_nuisance(name))


def make_registry(config, background):
    """Full-shape bin-local registry extended by the high-k nuisance copies.

    Parameters
    ----------
    config : SurveyConfig
        Parsed native survey configuration.
    background : CAMBBackground or object
        Prepared background with exact growth and geometry.

    Returns
    -------
    registry : ParameterRegistry
        Full-shape parameters of every nonempty bin, then one copy
        ``<name>_hk_<bin>`` of each bias and beta with the same fiducial and
        step. ``f_<bin>`` is omitted for bins without a galaxy field, where the
        growth rate stays at its fiducial value.
    """
    base = full_shape.make_registry(config, background)
    galaxy_bins = {
        str(index)
        for index, bin_config in enumerate(config.bins)
        if "f" in active_names(config, index)
    }
    kept, copies = [], []
    for parameter in base.parameters:
        name, index = parameter.id.rsplit("_", 1)
        if name == "f" and index not in galaxy_bins:
            continue
        kept.append(parameter)
        if _is_nuisance(name):
            copies.append(
                Parameter(
                    f"{name}{HIGH_K}_{index}",
                    parameter.fiducial,
                    "nuisance",
                    step=parameter.step,
                )
            )
    return ParameterRegistry(kept + copies)


def _bin_information(
    prepared_bin, index, k_max_ap, *, batch_size, step_scale, numerical, individuals
):
    """Joint and individual Fisher information of one bin with the k_max_ap split.

    Parameters
    ----------
    prepared_bin : PreparedBin
        Fixed bin state on the complete quadrature grid.
    index : int
        Zero-based redshift-bin index (suffix of the bin-local parameter IDs).
    k_max_ap : float
        Boundary between the full-shape and BAO-only regimes, in h_fid/Mpc.
    batch_size : int or None
        Maximum number of Fourier nodes per derivative batch; None evaluates all
        nodes at once.
    step_scale : float
        Positive multiplier of registered finite-difference steps.
    numerical : bool
        Force numerical derivatives when True.
    individuals : bool
        Also accumulate each selected spectrum with its own covariance.

    Returns
    -------
    joint : FisherResult
        Global-registry Fisher information of the joint selection.
    own : list of FisherResult
        One result per selected spectrum (empty if ``individuals`` is False).

    Raises
    ------
    ValueError
        If ``batch_size`` is not None and not a positive integer.

    Notes
    -----
    The model Jacobian is evaluated once per node batch. Above ``k_max_ap`` the
    smooth-dilation and growth columns are set to zero and each bias or beta
    column is moved to its high-k copy before the contraction with the fixed
    covariance factors.
    """
    from .derivatives import evaluate_derivatives
    from .fisher import fisher_from_factors
    from .forecast import _batch_size, _individual_factors
    from .results import FisherResult

    registry = prepared_bin.p3d.registry
    position = {pid: column for column, pid in enumerate(registry.ids)}
    suffix = f"_{index}"
    columns = np.array(
        [column for column, pid in enumerate(registry.ids) if pid.endswith(suffix)],
        dtype=np.intp,
    )
    fixed_high = [
        position[f"{name}{suffix}"]
        for name in (*SMOOTH, "f")
        if f"{name}{suffix}" in position
    ]
    moved_high = [
        (position[pid], position[f"{pid[: -len(suffix)]}{HIGH_K}{suffix}"])
        for pid in registry.ids
        if pid.endswith(suffix) and _is_nuisance(pid[: -len(suffix)])
    ]

    n_global = len(registry.ids)
    block = np.ix_(columns, columns)
    data = np.zeros((n_global, n_global))
    selected = prepared_bin.p3d.selection.selected_to_required
    if individuals:
        own_factors = _individual_factors(prepared_bin)
        own_data = [np.zeros_like(data) for _ in own_factors]
    n_node = len(prepared_bin.k)
    # same validation as the full_shape and bao_marginalized node loops
    size = _batch_size(batch_size, n_node)
    for start in range(0, n_node, size):
        part = slice(start, min(start + size, n_node))
        derivative = evaluate_derivatives(
            prepared_bin.p3d,
            prepared_bin.theta,
            prepared_bin.geometry.z_eval,
            prepared_bin.k[part],
            prepared_bin.mu[part],
            step_scale=step_scale,
            numerical=numerical,
        )
        jacobian = (prepared_bin.products[part, :, None] * derivative.jacobian)[
            :, selected, :
        ]

        # BAO regime: fixed smooth dilations and growth, separate nuisances
        high_k = prepared_bin.k[part] >= k_max_ap
        if high_k.any():
            for column in fixed_high:
                jacobian[high_k, :, column] = 0.0
            for column, copy in moved_high:
                jacobian[high_k, :, copy] = jacobian[high_k, :, column]
                jacobian[high_k, :, column] = 0.0

        jacobian = np.ascontiguousarray(jacobian[:, :, columns])
        data[block] += fisher_from_factors(jacobian, prepared_bin.factors[part])
        if individuals:
            for spectrum, factor in enumerate(own_factors):
                own_data[spectrum][block] += fisher_from_factors(
                    np.ascontiguousarray(jacobian[:, spectrum : spectrum + 1]),
                    factor[part],
                )
    own = [FisherResult(registry, item) for item in own_data] if individuals else []
    return FisherResult(registry, data), own


def run_bao_plus_ap(forecast, *, batch_size, step_scale, numerical, individuals=True):
    """Calculate selected joint and individual BAO plus broadband-AP constraints.

    Parameters
    ----------
    forecast : Forecast
        Native forecast facade; prepared state is reused when available.
    batch_size : int
        Maximum number of Fourier nodes per derivative batch.
    step_scale : float
        Positive multiplier of registered finite-difference steps.
    numerical : bool
        Force numerical derivatives when True.
    individuals : bool, optional
        Also calculate individual spectra; default is True.

    Returns
    -------
    result : SurveyResult
        Bin-local constraints on (alpha_iso_w, phi_w, phi_s), combined Fisher
        matrix and resolved numerical provenance.

    Notes
    -----
    Covariance, weights, noise and damping are fiducial and fixed. Rank-deficient
    constraints remain unavailable; no regularization is applied.
    """
    from .fields import PairSelection
    from .public import SpectrumConstraint, SurveyResult, _convergence
    from .results import combine_results
    from .survey import freeze
    from .survey_config import _background_values

    prepared = forecast.prepare()
    config = forecast.config
    k_max_ap = float(config.numerical["k_max_ap"])
    for spec in prepared.survey.bins:
        full_shape.validate_template_coverage(
            spec, step_scale=step_scale, numerical=numerical
        )
    joint, individual, excluded, joint_results = [], [], [], []
    fields = prepared.survey.fields
    active_bins = iter(zip(prepared.survey.bins, prepared.bins))
    selected_by_bin = {}
    for index, bin_config in enumerate(config.bins):
        sigma8, _ = _background_values(prepared.background, bin_config.z_eval)
        if bin_config.selected_pairs:
            spec, prepared_bin = next(active_bins)
            selected = {
                tuple(fields[i].id for i in pair)
                for pair in spec.p3d.selection.selected_pairs.tolist()
            }
        else:
            spec = prepared_bin = None
            selected = set()
        selected_by_bin[index] = sorted(selected)
        targets = tuple(f"{name}_{index}" for name in REPORTED_TARGETS)

        def record(result, pair, status=None):
            """Record active parameters and target constraints for one selection.

            Parameters
            ----------
            result : FisherResult or None
                Fisher calculation, or None for an excluded selection.
            pair : tuple of str or None
                Selected field IDs, or None for the joint result.
            status : str or None, optional
                Status for an absent result; computed results set their own.

            Returns
            -------
            constraint : SpectrumConstraint
                Result and availability status with the enclosing bin metadata.
            """
            ids = tuple(
                f"{name}_{index}"
                for name in (
                    ()
                    if spec is None
                    else active_names(config, index, None if pair is None else [pair])
                )
            )
            covariance = errors = correlations = None
            if result is not None:
                result = result.fix_except(ids)
                status, covariance, errors, correlations = reported_constraint(
                    result, targets
                )
            return SpectrumConstraint(
                index,
                f"desi2_accuracy-{bin_config.index}" if spec is None else spec.id,
                (bin_config.z_min, bin_config.z_max),
                bin_config.z_eval,
                "joint" if pair is None else "individual",
                pair,
                ids,
                status,
                result,
                None,
                None,
                None,
                targets,
                covariance,
                errors,
                correlations,
                (1.0, 1.0, 1.0),
                sigma8,
            )

        if prepared_bin is None:
            joint.append(record(None, None, "excluded"))
        else:
            result, own = _bin_information(
                prepared_bin,
                index,
                k_max_ap,
                batch_size=batch_size,
                step_scale=step_scale,
                numerical=numerical,
                individuals=individuals,
            )
            joint_results.append(result)
            joint.append(record(result, None))
            for pair_values, own_result in zip(
                spec.p3d.selection.selected_pairs.tolist(), own
            ):
                pair_names = tuple(fields[i].id for i in pair_values)
                individual.append(record(own_result, pair_names))
        for pair in PairSelection(fields).selected_pairs.tolist():
            pair_names = tuple(fields[i].id for i in pair)
            if pair_names not in selected:
                excluded.append(record(None, pair_names, "excluded"))
    combined = combine_results(joint_results)
    resolved = freeze(
        {
            "config": config.provenance,
            "inputs": prepared.input_identity,
            "parameter_order": prepared.survey.registry.ids,
            "requested_k_min": float(config.numerical["k_min"]),
            "requested_k_max": float(config.numerical["k_max"]),
            "k_max_ap": k_max_ap,
            "selected_pairs_by_bin": selected_by_bin,
            "target_names": REPORTED_TARGETS,
            "marginalized_model_parameters": ("alpha_iso_s", "f"),
            "high_k_convention": (
                "k >= k_max_ap: smooth dilations and f fixed at fiducial; "
                "biases and beta_lya as separate high-k nuisance parameters"
            ),
            "quadrature": dict(config.numerical),
            "covariance": "fiducial; individual spectra use their own covariance",
            "run": {
                "batch_size": batch_size,
                "step_scale": step_scale,
                "numerical": numerical,
                "individuals": individuals,
            },
        }
    )
    return SurveyResult(
        config,
        prepared,
        tuple(individual),
        tuple(joint),
        tuple(excluded),
        _convergence(prepared.bins),
        resolved,
        combined,
    )


def save_bao_plus_ap(result, output):
    """Write BAO plus broadband-AP matrices and metadata in schema version 1.

    Parameters
    ----------
    result : SurveyResult
        Completed BAO plus broadband-AP forecast.
    output : pathlib.Path
        Existing destination directory.

    Returns
    -------
    output : pathlib.Path
        Destination containing settings.json and results.npz.
    """
    return full_shape.save_full_shape(
        result, output, schema_name="fishhighz-bao-plus-ap-result"
    )
