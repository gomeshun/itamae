"""A fixed-redshift expected-number measure over subhalo properties."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from itamae.types import CATALOG_SCHEMA_VERSION, CatalogMetadata, WeightedSubhaloCatalog


def _flat_array(value: Any, name: str, *, dtype: type | None = None) -> np.ndarray:
    """Freeze aligned real values after any requested numerical dtype conversion.

    Parameters
    ----------
    value : array_like
        Finite real one-dimensional coordinate or statistical weight.
    name : str
        Physical column name for diagnostics.
    dtype : type, optional
        Output numerical type. Omission retains the original type, including
        Boolean physical survival flags. Weight factors request float64 before
        their storage becomes immutable.

    Returns
    -------
    numpy.ndarray
        Immutable array retaining shape and using the requested or original dtype.

    Raises
    ------
    ValueError
        If a column cannot represent finite real physical values.
    """
    array = np.asarray(value)
    if array.ndim != 1 or array.dtype.kind not in "biuf" or np.any(~np.isfinite(array)):
        raise ValueError(f"{name} must be a finite real one-dimensional array.")
    array = np.asarray(array, dtype=dtype)
    return np.frombuffer(array.tobytes(), dtype=array.dtype)


def _bin_edges(value: Any, name: str, *, positive: bool = False) -> np.ndarray:
    """Validate explicit bins before interpreting counts as a differential abundance.

    Parameters
    ----------
    value : array_like
        Physical bin edges in the coordinate's canonical units.
    name : str
        Coordinate name for diagnostics.
    positive : bool, optional
        Require positive edges for a logarithmic number density.

    Returns
    -------
    numpy.ndarray
        Strictly increasing finite one-dimensional edges.

    Raises
    ------
    ValueError
        If bins have undefined widths or logarithmic coordinates.
    """
    edges = _flat_array(value, name)
    if len(edges) < 2 or np.any(np.diff(edges) <= 0) or (positive and np.any(edges <= 0)):
        raise ValueError(
            f"{name} must contain increasing{' positive' if positive else ''} bin edges."
        )
    return edges


@dataclass(frozen=True, slots=True, init=False)
class SubhaloPopulation:
    """Represent the expected subhalo population at one output redshift.

    Parameters
    ----------
    columns : mapping of str to array_like, shape (n,)
        Aligned physical properties. Canonical units are Msun, Mpc, km/s and
        dimensionless redshift. Typical names are ``m_bound``, ``vmax``, ``rmax``.
    weights : array_like or mapping of str to array_like
        Final nonnegative expected counts, or explicit independent factors
        using the WeightedSubhaloCatalog convention (``weight_base`` required).
    redshift : float
        Nonnegative output redshift of the entire population.
    metadata : mapping, optional
        Scientific provenance. Missing catalogue identifiers are explicitly
        labelled ``user-supplied``; evolution models provide their actual identities.

    Notes
    -----
    The normalization is E[N], rather than a probability normalized to unity.
    Physical columns and weight factors are copied into immutable storage;
    factors first use the catalogue's float64 count representation. Histogram
    methods return numerical counts/densities and edges, ready for a plotting library.
    Poisson sampling realizes this intensity and adds no merger-tree correlations.
    """

    catalog: WeightedSubhaloCatalog
    redshift: float

    def __init__(
        self,
        columns: Mapping[str, Any],
        weights: Any,
        *,
        redshift: float,
        metadata: CatalogMetadata | Mapping[str, Any] | None = None,
    ) -> None:
        """Fix an output epoch and retain each independent abundance factor once.

        Parameters
        ----------
        columns : mapping
            Finite aligned one-dimensional physical columns in canonical units.
        weights : array_like or mapping
            Expected counts or named independent catalogue weight factors.
        redshift : float
            Finite nonnegative population epoch.
        metadata : CatalogMetadata or mapping, optional
            Model, cosmology/backend and numerical provenance.

        Raises
        ------
        ValueError
            If coordinates, weights or epoch are inconsistent.
        """
        epoch = np.asarray(redshift)
        if (
            epoch.shape != ()
            or epoch.dtype.kind not in "iuf"
            or not np.isfinite(epoch)
            or epoch < 0
        ):
            raise ValueError("Population redshift must be one finite nonnegative number.")
        frozen_columns = {name: _flat_array(value, name) for name, value in columns.items()}
        factors = weights if isinstance(weights, Mapping) else {"weight_base": weights}
        frozen_weights = {
            name: _flat_array(value, name, dtype=float) for name, value in factors.items()
        }
        provenance = dict(
            metadata.as_mapping() if isinstance(metadata, CatalogMetadata) else (metadata or {})
        )
        if "redshift" in provenance and provenance["redshift"] != float(epoch):
            raise ValueError("Population metadata redshift must match the output epoch.")
        provenance.setdefault("schema_version", CATALOG_SCHEMA_VERSION)
        provenance.setdefault("model_identifier", "user-supplied-population")
        provenance.setdefault("backend_identifier", "canonical:numpy")
        provenance["redshift"] = float(epoch)
        object.__setattr__(
            self,
            "catalog",
            WeightedSubhaloCatalog(
                columns=frozen_columns,
                weights=frozen_weights,
                metadata=provenance,
            ),
        )
        object.__setattr__(self, "redshift", float(epoch))

    @classmethod
    def from_catalog(cls, catalog: WeightedSubhaloCatalog, *, redshift: float) -> SubhaloPopulation:
        """Expose an existing numerical catalogue as a fixed-epoch population.

        Parameters
        ----------
        catalog : WeightedSubhaloCatalog
            Physical nodes and their uncombined statistical weight factors.
        redshift : float
            Output epoch shared by every catalogue node.

        Returns
        -------
        SubhaloPopulation
            Immutable population preserving the original factorization.
        """
        return cls(catalog.columns, catalog.weights, redshift=redshift, metadata=catalog.metadata)

    @property
    def columns(self) -> Mapping[str, np.ndarray]:
        """Return aligned subhalo properties for evaluating observables.

        Returns
        -------
        mapping
            Immutable named physical arrays in canonical units.
        """
        return self.catalog.columns

    @property
    def weights(self) -> np.ndarray:
        """Return the expected counts after combining independent factors once.

        Returns
        -------
        numpy.ndarray
            One nonnegative expected-count weight for each physical node.
        """
        return self.catalog.weight_final

    @property
    def metadata(self) -> Mapping[str, Any]:
        """Return the model and numerical provenance of this population.

        Returns
        -------
        mapping
            Catalogue provenance including the fixed output redshift.
        """
        metadata = self.catalog.metadata
        return metadata.as_mapping() if isinstance(metadata, CatalogMetadata) else metadata

    @property
    def total_number(self) -> float:
        """Return the expected number of subhaloes in the represented domain.

        Returns
        -------
        float
            Sum of final expected-count weights, including survival factors.
        """
        return self.integrate(1.0)

    def integrate(self, observable: Any) -> float:
        """Integrate an observable against the population's number measure.

        Parameters
        ----------
        observable : str, array_like or callable
            A column name, scalar/aligned values, or ``observable(columns)``.
            For example ``"m_bound"`` returns total expected bound mass.

        Returns
        -------
        float
            Sum_i weight_i observable_i, in the observable's physical units.

        Raises
        ------
        ValueError
            If the observable is nonfinite or has a different node shape.
        """
        values = self.columns[observable] if isinstance(observable, str) else observable
        values = values(self.columns) if callable(values) else values
        array = np.asarray(values)
        if array.shape == ():
            array = np.full(self.catalog.shape, array)
        return self.catalog.weighted_sum(array)

    def select(self, mask: Any) -> SubhaloPopulation:
        """Restrict the number measure to nodes satisfying a physical selection.

        Parameters
        ----------
        mask : array_like of bool, shape (n,)
            Selection evaluated on the aligned population properties.

        Returns
        -------
        SubhaloPopulation
            Selected nodes with identical epoch and retained weight factors.

        Raises
        ------
        ValueError
            If the selection is not a Boolean mask of the node shape.
        """
        mask = np.asarray(mask)
        if mask.dtype.kind != "b" or mask.shape != self.catalog.shape:
            raise ValueError("Population selection must be an aligned Boolean mask.")
        return type(self).from_catalog(self.catalog.select(mask), redshift=self.redshift)

    def marginalize(self, *, keep: Sequence[str]) -> SubhaloPopulation:
        """Project the number measure onto explicitly retained physical coordinates.

        Parameters
        ----------
        keep : sequence of str
            Nonempty set of existing column names to retain.

        Returns
        -------
        SubhaloPopulation
            Projected nodes with unchanged counts. Coincident projected nodes
            remain separate; integrations and histograms sum their weights.
        """
        if isinstance(keep, str) or not keep:
            raise ValueError("keep must be a nonempty sequence of column names.")
        return type(self)(
            {name: self.columns[name] for name in keep},
            self.catalog.weights,
            redshift=self.redshift,
            metadata=self.metadata,
        )

    def histogram(self, column: str, bins: Any) -> tuple[np.ndarray, np.ndarray]:
        """Count the expected subhaloes in physical one-dimensional bins.

        Parameters
        ----------
        column : str
            Existing physical column name.
        bins : array_like
            Strictly increasing explicit edges in the column's units.

        Returns
        -------
        counts : numpy.ndarray
            Expected numbers per bin, without probability normalization.
        edges : numpy.ndarray
            Physical bin edges. The final bin includes its right edge.
        """
        edges = _bin_edges(bins, "histogram bins")
        return self.catalog.weighted_histogram(column, bins=edges)

    def histogram2d(
        self,
        x: str,
        y: str,
        bins: tuple[Any, Any],
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Count expected subhaloes in joint physical-property bins.

        Parameters
        ----------
        x, y : str
            Existing physical column names, assigned to the first/second axes.
        bins : tuple of array_like
            Explicit increasing edges for each coordinate, in physical units.

        Returns
        -------
        counts : numpy.ndarray, shape (nx, ny)
            Expected counts, with first array index corresponding to x.
        x_edges, y_edges : numpy.ndarray
            Physical edges, ready for pcolormesh(x_edges, y_edges, counts.T).
        """
        if len(bins) != 2:
            raise ValueError("histogram2d requires one edge array per coordinate.")
        x_edges = _bin_edges(bins[0], "x bins")
        y_edges = _bin_edges(bins[1], "y bins")
        with np.errstate(over="raise", invalid="raise"):
            try:
                result = np.histogram2d(
                    self.columns[x], self.columns[y], bins=(x_edges, y_edges), weights=self.weights
                )
            except FloatingPointError as error:
                raise ValueError("Population histogram counts must remain finite.") from error
        if np.any(~np.isfinite(result[0])):
            raise ValueError("Population histogram counts must remain finite.")
        return result

    def mass_function(
        self,
        bins: Any,
        *,
        logarithm: str = "ln",
        column: str = "m_bound",
    ) -> tuple[np.ndarray, np.ndarray]:
        """Calculate dN/dln(m) or dN/dlog10(m) from physical mass bins.

        Parameters
        ----------
        bins : array_like
            Positive increasing mass edges in Msun.
        logarithm : {"ln", "log10"}, optional
            Logarithm defining the differential abundance's bin width.
        column : str, optional
            Mass column, defaulting to the evolved bound mass.

        Returns
        -------
        abundance : numpy.ndarray
            Expected count divided by each selected logarithmic bin width.
        edges : numpy.ndarray
            Original physical mass edges in Msun.

        Notes
        -----
        Integrating abundance against the matching logarithmic bin widths
        recovers the expected counts inside the supplied mass range.
        """
        edges = _bin_edges(bins, "mass bins", positive=True)
        if logarithm not in ("ln", "log10"):
            raise ValueError("logarithm must be 'ln' or 'log10'.")
        log = np.log if logarithm == "ln" else np.log10
        counts, edges = self.histogram(column, edges)
        return counts / np.diff(log(edges)), edges

    def vmax_rmax_distribution(
        self,
        vmax_bins: Any,
        rmax_bins: Any,
        *,
        logarithm: str | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Bin maximum circular velocity and its radius as counts or density.

        Parameters
        ----------
        vmax_bins : array_like
            Positive maximum-circular-speed edges in km/s.
        rmax_bins : array_like
            Positive corresponding-radius edges in Mpc.
        logarithm : {None, "ln", "log10"}, optional
            None returns counts; otherwise divide by the product of the two
            indicated logarithmic bin widths.

        Returns
        -------
        values : numpy.ndarray
            Expected counts or d2N/(dlog(vmax) dlog(rmax)), shape (nv, nr).
        vmax_edges, rmax_edges : numpy.ndarray
            Original physical edges, suitable for direct plotting.
        """
        v_edges = _bin_edges(vmax_bins, "vmax bins", positive=True)
        r_edges = _bin_edges(rmax_bins, "rmax bins", positive=True)
        if logarithm not in (None, "ln", "log10"):
            raise ValueError("logarithm must be None, 'ln' or 'log10'.")
        values, _, _ = self.histogram2d("vmax", "rmax", (v_edges, r_edges))
        if logarithm is not None:
            log = np.log if logarithm == "ln" else np.log10
            values = values / np.multiply.outer(np.diff(log(v_edges)), np.diff(log(r_edges)))
        return values, v_edges, r_edges

    def sample(self, rng: np.random.Generator) -> Mapping[str, np.ndarray]:
        """Draw independent Poisson counts from this expected-number measure.

        Parameters
        ----------
        rng : numpy.random.Generator
            Explicit random generator for reproducibility.

        Returns
        -------
        mapping
            Repeated physical rows with a Poisson-distributed number of objects.

        Notes
        -----
        This samples the one-point intensity. Correlations of a particular
        merger tree require a separate stochastic model and are not inferred.
        """
        return self.catalog.poisson_realization(rng)
