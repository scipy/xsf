"""Test xsf functions work on GPU through CuPy.

Beyond cupy and pytest, also requires xsref and polars packages to be installed.
Should be run with pytest-isolate or pytest-forked to isolate tests
in separate processes since memory corruption on GPU can cause
failures to occur in unrelated tests.
"""

import os
import numpy as np
import polars as pl
import pytest

from packaging.version import Version
from pathlib import Path

from xsref.float_tools import extended_relative_error
from xsref.tables import get_input_rows, get_output_rows, get_tables_path


#------------------------------------------------------------------------------
# Check if a module is present to be used in tests
#
# Copied from
# https://github.com/scipy/scipy/blob/1cbfa1c894557041d9825d6754a2c48fc3bec484/scipy/special/_testutils.py
#------------------------------------------------------------------------------

class MissingModule:
    def __init__(self, name):
        self.name = name


def check_version(module, min_ver):
    if type(module) is MissingModule:
        return pytest.mark.skip(reason=f"{module.name} is not installed")
    return pytest.mark.skipif(
        Version(module.__version__) < Version(min_ver),
        reason=f"{module.__name__} version >= {min_ver} required",
    )

#------------------------------------------------------------------------------

try:
    import cupy  # type: ignore
except (ImportError, AttributeError):
    cupy = MissingModule("cupy")


def _get_cols_helper(table_path, xp):
    # This is more complicated than need be due to an oversight in xsref
    # functions for getting tables. The table metadata for input, output,
    # and err tables has the input and output types, but does not have
    # the column types of the current table, and does not contain the info
    # of whether current table is an input, output, or err table. It also
    # provides separate functions to get input rows from an input table,
    # output rows from an output table, and provides no function to get
    # rows from an err table (though this last task is easy to do because
    # there are no complex types involved in an err table).
    # TODO: Update xsref tables to contain the table's column types
    # in the metadata, and provide a single function for getting rows
    # from tables as lists of tuples that uses this metadata.
    table_name = table_path.name.lower()
    if table_name.startswith("in_"):
        rows = get_input_rows(table_path)
    elif table_name.startswith("out_"):
        rows = get_output_rows(table_path)
    elif table_name.startswith("err_"):
        table = pl.read_parquet(table_path)
        rows = table.to_numpy()
    else:
        raise ValueError(f"Unrecognized table type: {table_path.name}")
    result = tuple(xp.asarray(col) for col in zip(*rows))
    if len(result) == 1:
        result = result[0]
    return result


def get_cols_as_cupy(table_path):
    return _get_cols_helper(table_path, cupy)


def get_cols_as_numpy(table_path):
    return _get_cols_helper(table_path, np)


XSF_INCLUDE_DIR = Path(os.environ["CONDA_PREFIX"]) / "include"


def get_tables_for_func(func_name):
    tables_path = get_tables_path() / "scipy_special_tests" / func_name
    input_tables = list(tables_path.glob("In_*.parquet"))
    output_tables = [
        path.parent / path.name.replace("In_", "Out_") for path in input_tables
    ]
    err_tables = []
    for path in input_tables:
        types = path.name.removesuffix(".parquet").replace("In_", "")
        name = f"Err_{types}_other.parquet"
        err_tables.append(path.parent / name)
    return list(zip(input_tables, output_tables, err_tables))


def get_preamble(header):
    header_path = (XSF_INCLUDE_DIR / Path(header)).resolve()
    return f'#include "{header_path}"'


# xsf requires C++17, which CuPy uses by default from version 14.
@check_version(cupy, "14.0.0")
class TestCuPy:
    def _adjust_tol(self, tol, *, wiggle=16):
        return wiggle * np.maximum(tol, np.finfo(tol.dtype).eps)

    def _flush_subnormals(self, out, desired):
        # CuPy compiles kernels with -ftz=true, which flushes float32 subnormals
        # to zero. Accept zero where the reference value is a float32 subnormal.
        if desired.dtype != np.float32:
            return desired
        flushed = (out == 0) & (np.abs(desired) < np.finfo(np.float32).tiny)
        return np.where(flushed, out, desired)

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("beta")
    )
    def test_beta(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        beta = cupy._core.create_ufunc(
            "cupyx_scipy_special_beta",
            (
                ("ll->d", "out0 = xsf::beta(double(in0), double(in1))"),
                ("LL->d", "out0 = xsf::beta(double(in0), double(in1))"),
                ("ee->d", "out0 = xsf::beta(double(in0), double(in1))"),
                "ff->f",
                "dd->d",
            ),
            "out0 = xsf::beta(in0, in1)",
            preamble=get_preamble("xsf/beta.h"),
        )

        a, b = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(beta(a, b))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("binom")
    )
    def test_binom(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        binom = cupy._core.create_ufunc(
            "cupyx_scipy_special_binom",
            ("ff->f", "dd->d"),
            "out0 = xsf::binom(in0, in1)",
            preamble=get_preamble("xsf/binom.h"),
        )

        n, k = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(binom(n, k))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("gamma")
    )
    def test_gamma(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        gamma = cupy._core.create_ufunc(
            "cupyx_scipy_special_gamma",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::gamma(in0)",
            preamble=get_preamble("xsf/gamma.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(gamma(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("digamma")
    )
    def test_digamma(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        digamma = cupy._core.create_ufunc(
            "cupyx_scipy_special_digamma",
            (
                ("l->d", "out0 = xsf::digamma(double(in0))"),
                ("e->d", "out0 = xsf::digamma(double(in0))"),
                "f->f",
                "d->d",
                "F->F",
                "D->D",
            ),
            "out0 = xsf::digamma(in0)",
            preamble=get_preamble("xsf/digamma.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(digamma(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("ellipkinc")
    )
    def test_ellipkinc(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        ellipkinc = cupy._core.create_ufunc(
            "cupyx_scipy_special_ellipkinc",
            ("ff->f", "dd->d"),
            "out0 = xsf::ellipkinc(in0, in1)",
            preamble=get_preamble("xsf/ellip.h"),
        )

        phi, m = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(ellipkinc(phi, m))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("ellipeinc")
    )
    def test_ellipeinc(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        ellipeinc = cupy._core.create_ufunc(
            "cupyx_scipy_special_ellipeinc",
            ("ff->f", "dd->d"),
            "out0 = xsf::ellipeinc(in0, in1)",
            preamble=get_preamble("xsf/ellip.h"),
        )

        phi, m = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(ellipeinc(phi, m))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("ellipe")
    )
    def test_ellipe(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        ellipe = cupy._core.create_ufunc(
            "cupyx_scipy_special_ellipe",
            ("f->f", "d->d"),
            "out0 = xsf::ellipe(in0)",
            preamble=get_preamble("xsf/ellip.h"),
        )

        m = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(ellipe(m))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("ellipk")
    )
    def test_ellipk(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        ellipk = cupy._core.create_ufunc(
            "cupyx_scipy_special_ellipk",
            ("f->f", "d->d"),
            "out0 = xsf::ellipk(in0)",
            preamble=get_preamble("xsf/ellip.h"),
        )

        m = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(ellipk(m))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("ellipkm1")
    )
    def test_ellipkm1(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        ellipkm1 = cupy._core.create_ufunc(
            "cupyx_scipy_special_ellipkm1",
            ("f->f", "d->d"),
            "out0 = xsf::ellipkm1(in0)",
            preamble=get_preamble("xsf/ellip.h"),
        )

        p = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(ellipkm1(p))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("ellipj")
    )
    def test_ellipj(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        ellipj = cupy._core.create_ufunc(
            "cupyx_scipy_special_ellipj",
            ("ff->ffff", "dd->dddd"),
            "xsf::ellipj(in0, in1, out0, out1, out2, out3)",
            preamble=get_preamble("xsf/ellip.h"),
        )

        u, m = get_cols_as_cupy(input_path)
        out = map(cupy.asnumpy, ellipj(u, m))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        for out_i, desired_i, rtol_i in zip(out, desired, rtol, strict=True):
            assert np.all(
                extended_relative_error(out_i, desired_i)
                <= self._adjust_tol(rtol_i)
            )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("expn")
    )
    def test_expn(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        expn = cupy._core.create_ufunc(
            "cupyx_scipy_special_expn",
            ("ff->f", "dd->d"),
            "out0 = xsf::cephes::expn(in0, in1)",
            preamble=get_preamble("xsf/cephes/expn.h"),
        )

        n, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(expn(n, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("gdtrib")
    )
    def test_gdtrib(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        gdtrib = cupy._core.create_ufunc(
            "cupyx_scipy_special_gdtrib",
            ("fff->f", "ddd->d"),
            "out0 = xsf::gdtrib(in0, in1, in2)",
            preamble=get_preamble("xsf/cdflib.h"),
        )

        a, p, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(gdtrib(a, p, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("hyp2f1")
    )
    def test_hyp2f1(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        hyp2f1 = cupy._core.create_ufunc(
            "cupyx_scipy_special_hyp2f1",
            ("ffff->f", "dddd->d", "fffF->F", "dddD->D"),
            "out0 = xsf::hyp2f1(in0, in1, in2, in3)",
            preamble=get_preamble("xsf/hyp2f1.h"),
        )

        a, b, c, z = get_cols_as_cupy(input_path)
        if not cupy.iscomplexobj(z):
            pytest.xfail(
                "Real valued hyp2f1 currently broken on GPU due to use of"
                " recursion."
            )
        out = cupy.asnumpy(hyp2f1(a, b, c, z))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("lambertw")
    )
    def test_lambertw(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        _lambertw_scalar = cupy._core.create_ufunc(
            "cupyx_scipy_special_lambertw_scalar",
            ("Dld->D", "Flf->F"),
            "out0 = xsf::lambertw(in0, in1, in2)",
            preamble=get_preamble("xsf/lambertw.h"),
        )

        # A parameter called tol, not to be confused with the rtol for assessing
        # accuracy.
        z, k, tol = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(_lambertw_scalar(z, k, tol))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("sici")
    )
    def test_sici(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        sici = cupy._core.create_ufunc(
            "cupyx_scipy_special_sici",
            (
                (
                    "f->ff",
                    """
                    float si, ci;
                    xsf::sici(in0, si, ci);
                    out0 = si; out1 = ci;
                    """,
                ),
                (
                    "d->dd",
                    """
                    double si, ci;
                    xsf::sici(in0, si, ci);
                    out0 = si; out1 = ci;
                    """,
                ),
                (
                    "F->FF",
                    """
                    complex<float> si, ci;
                    xsf::sici(in0, si, ci);
                    out0 = si; out1 = ci;
                    """,
                ),
                (
                    "D->DD",
                    """
                    complex<double> si, ci;
                    xsf::sici(in0, si, ci);
                    out0 = si; out1 = ci;
                    """,
                ),
            ),
            preamble=get_preamble("xsf/sici.h"),
        )

        x = get_cols_as_cupy(input_path)
        if cupy.iscomplexobj(x):
            pytest.xfail("Known bug, returning nan instead of a complex infinity.")
        out0, out1 = map(cupy.asnumpy, sici(x))

        desired0, desired1 = get_cols_as_numpy(output_path)
        rtol0, rtol1 = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out0, desired0) <= self._adjust_tol(rtol0)
        )
        assert np.all(
            extended_relative_error(out1, desired1) <= self._adjust_tol(rtol1)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("shichi")
    )
    def test_shichi(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        shichi = cupy._core.create_ufunc(
            "cupyx_scipy_special_shichi",
            (
                (
                    "f->ff",
                    """
                    float shi, chi;
                    xsf::shichi(in0, shi, chi);
                    out0 = shi; out1 = chi;
                    """,
                ),
                (
                    "d->dd",
                    """
                    double shi, chi;
                    xsf::shichi(in0, shi, chi);
                    out0 = shi; out1 = chi;
                    """,
                ),
                (
                    "F->FF",
                    """
                    complex<float> shi, chi;
                    xsf::shichi(in0, shi, chi);
                    out0 = shi; out1 = chi;
                    """,
                ),
                (
                    "D->DD",
                    """
                    complex<double> shi, chi;
                    xsf::shichi(in0, shi, chi);
                    out0 = shi; out1 = chi;
                    """,
                ),
            ),
            preamble=get_preamble("xsf/sici.h"),
        )

        x = get_cols_as_cupy(input_path)
        if cupy.iscomplexobj(x):
            pytest.xfail("Known bug, returning nan instead of a complex infinity.")
        out0, out1 = map(cupy.asnumpy, shichi(x))

        desired0, desired1 = get_cols_as_numpy(output_path)
        rtol0, rtol1 = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out0, desired0) <= self._adjust_tol(rtol0)
        )
        assert np.all(
            extended_relative_error(out1, desired1) <= self._adjust_tol(rtol1)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("erf")
    )
    def test_erf(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        erf = cupy._core.create_ufunc(
            "cupyx_scipy_special_erf",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::erf(in0)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(erf(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("erfc")
    )
    def test_erfc(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        erfc = cupy._core.create_ufunc(
            "cupyx_scipy_special_erfc",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::erfc(in0)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(erfc(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)

        # CuPy returns nan + nanj for this case, but test expects
        # -inf + infj.
        skip = x.get() == (-21092.63667768141-7.794025022440267e+201j)
        out, desired, rtol = out[~skip], desired[~skip], rtol[~skip]

        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("erfcx")
    )
    def test_erfcx(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        erfcx = cupy._core.create_ufunc(
            "cupyx_scipy_special_erfcx",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::erfcx(in0)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(erfcx(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("erfi")
    )
    def test_erfi(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        erfi = cupy._core.create_ufunc(
            "cupyx_scipy_special_erfi",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::erfi(in0)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(erfi(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("voigt_profile")
    )
    def test_voigt_profile(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        voigt_profile = cupy._core.create_ufunc(
            "cupyx_scipy_special_voigt_profile",
            ("fff->f", "ddd->d"),
            "out0 = xsf::voigt_profile(in0, in1, in2)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x, sigma, gamma = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(voigt_profile(x, sigma, gamma))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("wofz")
    )
    def test_wofz(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        wofz = cupy._core.create_ufunc(
            "cupyx_scipy_special_wofz",
            ("F->F", "D->D"),
            "out0 = xsf::wofz(in0)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(wofz(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("dawsn")
    )
    def test_dawsn(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        dawsn = cupy._core.create_ufunc(
            "cupyx_scipy_special_dawsn",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::dawsn(in0)",
            preamble=get_preamble("xsf/erf.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(dawsn(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("zeta")
    )
    def test_zeta(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        zeta = cupy._core.create_ufunc(
            "cupyx_scipy_special_zeta",
            ("ff->f", "dd->d"),
            "out0 = xsf::zeta(in0, in1)",
            preamble=get_preamble("xsf/zeta.h"),
        )

        x, q = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(zeta(x, q))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("riemann_zeta")
    )
    def test_riemann_zeta(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        riemann_zeta = cupy._core.create_ufunc(
            "cupyx_scipy_special_riemann_zeta",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::riemann_zeta(in0)",
            preamble=get_preamble("xsf/zeta.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(riemann_zeta(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("zetac")
    )
    def test_zetac(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        zetac = cupy._core.create_ufunc(
            "cupyx_scipy_special_zetac",
            ("f->f", "d->d"),
            "out0 = xsf::zetac(in0)",
            preamble=get_preamble("xsf/zeta.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(zetac(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("kolmogorov")
    )
    def test_kolmogorov(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        kolmogorov = cupy._core.create_ufunc(
            "cupyx_scipy_special_kolmogorov",
            ("f->f", "d->d"),
            "out0 = xsf::kolmogorov(in0)",
            preamble=get_preamble("xsf/stats.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(kolmogorov(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("kolmogc")
    )
    def test_kolmogc(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        kolmogc = cupy._core.create_ufunc(
            "cupyx_scipy_special_kolmogc",
            ("f->f", "d->d"),
            "out0 = xsf::kolmogc(in0)",
            preamble=get_preamble("xsf/stats.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(kolmogc(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("kolmogi")
    )
    def test_kolmogi(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        kolmogi = cupy._core.create_ufunc(
            "cupyx_scipy_special_kolmogi",
            ("f->f", "d->d"),
            "out0 = xsf::kolmogi(in0)",
            preamble=get_preamble("xsf/stats.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(kolmogi(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("kolmogci")
    )
    def test_kolmogci(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        kolmogci = cupy._core.create_ufunc(
            "cupyx_scipy_special_kolmogci",
            ("f->f", "d->d"),
            "out0 = xsf::kolmogci(in0)",
            preamble=get_preamble("xsf/stats.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(kolmogci(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("kolmogp")
    )
    def test_kolmogp(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        kolmogp = cupy._core.create_ufunc(
            "cupyx_scipy_special_kolmogp",
            ("f->f", "d->d"),
            "out0 = xsf::kolmogp(in0)",
            preamble=get_preamble("xsf/stats.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(kolmogp(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("smirnov")
    )
    def test_smirnov(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        smirnov = cupy._core.create_ufunc(
            "cupyx_scipy_special_smirnov",
            ("lf->f", "ld->d"),
            "out0 = xsf::smirnov(in0, in1)",
            preamble=get_preamble("xsf/stats.h"),
        )

        n, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(smirnov(n, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("smirnovc")
    )
    def test_smirnovc(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        smirnovc = cupy._core.create_ufunc(
            "cupyx_scipy_special_smirnovc",
            ("lf->f", "ld->d"),
            "out0 = xsf::smirnovc(in0, in1)",
            preamble=get_preamble("xsf/stats.h"),
        )

        n, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(smirnovc(n, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("smirnovi")
    )
    def test_smirnovi(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        smirnovi = cupy._core.create_ufunc(
            "cupyx_scipy_special_smirnovi",
            ("lf->f", "ld->d"),
            "out0 = xsf::smirnovi(in0, in1)",
            preamble=get_preamble("xsf/stats.h"),
        )

        n, p = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(smirnovi(n, p))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("smirnovci")
    )
    def test_smirnovci(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        smirnovci = cupy._core.create_ufunc(
            "cupyx_scipy_special_smirnovci",
            ("lf->f", "ld->d"),
            "out0 = xsf::smirnovci(in0, in1)",
            preamble=get_preamble("xsf/stats.h"),
        )

        n, p = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(smirnovci(n, p))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("smirnovp")
    )
    def test_smirnovp(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        smirnovp = cupy._core.create_ufunc(
            "cupyx_scipy_special_smirnovp",
            ("lf->f", "ld->d"),
            "out0 = xsf::smirnovp(in0, in1)",
            preamble=get_preamble("xsf/stats.h"),
        )

        n, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(smirnovp(n, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("airy")
    )
    def test_airy(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        if "cd" in input_path.stem:
            pytest.skip("Complex airy uses AMOS, which is CPU-only.")
        airy = cupy._core.create_ufunc(
            "cupyx_scipy_special_airy",
            ("f->ffff", "d->dddd"),
            "xsf::cephes::airy(in0, &out0, &out1, &out2, &out3)",
            preamble=get_preamble("xsf/cephes/airy.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = map(cupy.asnumpy, airy(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        for out_i, desired_i, rtol_i in zip(out, desired, rtol, strict=True):
            assert np.all(
                extended_relative_error(out_i, desired_i)
                <= self._adjust_tol(rtol_i)
            )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("iv_ratio")
    )
    def test_iv_ratio(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        iv_ratio = cupy._core.create_ufunc(
            "cupyx_scipy_special_iv_ratio",
            ("ff->f", "dd->d"),
            "out0 = xsf::iv_ratio(in0, in1)",
            preamble=get_preamble("xsf/iv_ratio.h"),
        )

        v, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(iv_ratio(v, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("iv_ratio_c")
    )
    def test_iv_ratio_c(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        iv_ratio_c = cupy._core.create_ufunc(
            "cupyx_scipy_special_iv_ratio_c",
            ("ff->f", "dd->d"),
            "out0 = xsf::iv_ratio_c(in0, in1)",
            preamble=get_preamble("xsf/iv_ratio.h"),
        )

        v, x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(iv_ratio_c(v, x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_iv_ratioinv(self, dtype):
        # There are no xsref tables for iv_ratioinv. The inputs are exactly
        # representable in float32. Finite nonzero reference values were computed
        # with mpmath:
        #
        # import mpmath
        # mpmath.mp.dps = 50
        # for v, r in [(0.5, 0.25), (0.75, 0.75), (1, 0.125), (2.5, 0.875),
        #              (100, 0.5), (1000, 0.0625)]:
        #     def f(x):
        #         return mpmath.besseli(v, x) / mpmath.besseli(v - 1, x) - r
        #     print(float(mpmath.findroot(f, (1e-3, 1e3), solver="bisect",
        #                                 maxsteps=500)))
        iv_ratioinv = cupy._core.create_ufunc(
            "cupyx_scipy_special_iv_ratioinv",
            ("ff->f", "dd->d"),
            "out0 = xsf::iv_ratioinv(in0, in1)",
            preamble=get_preamble("xsf/iv_ratio.h"),
        )

        cases = np.asarray(
            [
                # v, r, desired
                (0.5, 0.25, 0.25541281188299536),
                (0.75, 0.75, 1.6274646403962925),
                (1.0, 0.125, 0.2519789398271852),
                (2.5, 0.875, 15.446221994736165),
                (100.0, 0.5, 133.06743897423368),
                (1000.0, 0.0625, 125.48970826812419),
                (1.0, 0.0, 0.0),
                (1.0, 1.0, np.inf),
                (0.25, 0.5, np.nan),
                (1.0, 2.0, np.nan),
                (np.nan, 0.5, np.nan),
            ],
            dtype=dtype,
        )
        v, r, desired = cases.T
        out = cupy.asnumpy(iv_ratioinv(cupy.asarray(v), cupy.asarray(r)))

        assert out.dtype == dtype
        np.testing.assert_allclose(out, desired, rtol=16 * np.finfo(dtype).eps)

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("expit")
    )
    def test_expit(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        expit = cupy._core.create_ufunc(
            "cupyx_scipy_special_expit",
            ("f->f", "d->d"),
            "out0 = xsf::expit(in0)",
            preamble=get_preamble("xsf/log_exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(expit(x))

        desired = get_cols_as_numpy(output_path)
        desired = self._flush_subnormals(out, desired)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("exprel")
    )
    def test_exprel(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        exprel = cupy._core.create_ufunc(
            "cupyx_scipy_special_exprel",
            ("f->f", "d->d"),
            "out0 = xsf::exprel(in0)",
            preamble=get_preamble("xsf/log_exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(exprel(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("logit")
    )
    def test_logit(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        logit = cupy._core.create_ufunc(
            "cupyx_scipy_special_logit",
            ("f->f", "d->d"),
            "out0 = xsf::logit(in0)",
            preamble=get_preamble("xsf/log_exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(logit(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("log_expit")
    )
    def test_log_expit(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        log_expit = cupy._core.create_ufunc(
            "cupyx_scipy_special_log_expit",
            ("f->f", "d->d"),
            "out0 = xsf::log_expit(in0)",
            preamble=get_preamble("xsf/log_exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(log_expit(x))

        desired = get_cols_as_numpy(output_path)
        desired = self._flush_subnormals(out, desired)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_log1mexp(self, dtype):
        # There are no xsref tables for log1mexp. The inputs are exactly
        # representable in float32. Finite reference values were computed with
        # mpmath:
        #
        # import mpmath
        # mpmath.mp.dps = 50
        # for x in [-50.0, -2.0, -1.0, -0.5, -2.0**-20]:
        #     print(float(mpmath.log(-mpmath.expm1(x))))
        log1mexp = cupy._core.create_ufunc(
            "cupyx_scipy_special_log1mexp",
            ("f->f", "d->d"),
            "out0 = xsf::log1mexp(in0)",
            preamble=get_preamble("xsf/log_exp.h"),
        )

        x = cupy.asarray(
            [-np.inf, -50.0, -2.0, -1.0, -0.5, -(2.0**-20), 0.0, 1.0, np.nan],
            dtype=dtype,
        )
        out = cupy.asnumpy(log1mexp(x))

        desired = np.asarray(
            [
                0.0,
                -1.9287498479639178e-22,
                -0.14541345786885906,
                -0.4586751453870819,
                -0.9327521295671886,
                -13.862944088036027,
                -np.inf,
                np.nan,
                np.nan,
            ],
            dtype=dtype,
        )
        assert out.dtype == dtype
        np.testing.assert_allclose(out, desired, rtol=16 * np.finfo(dtype).eps)

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("expm1")
    )
    def test_expm1(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        expm1 = cupy._core.create_ufunc(
            "cupyx_scipy_special_expm1",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::expm1(in0)",
            preamble=get_preamble("xsf/exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(expm1(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("exp2")
    )
    def test_exp2(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        exp2 = cupy._core.create_ufunc(
            "cupyx_scipy_special_exp2",
            ("f->f", "d->d"),
            "out0 = xsf::exp2(in0)",
            preamble=get_preamble("xsf/exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(exp2(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("exp10")
    )
    def test_exp10(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        exp10 = cupy._core.create_ufunc(
            "cupyx_scipy_special_exp10",
            ("f->f", "d->d"),
            "out0 = xsf::exp10(in0)",
            preamble=get_preamble("xsf/exp.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(exp10(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("log1p")
    )
    def test_log1p(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        log1p = cupy._core.create_ufunc(
            "cupyx_scipy_special_log1p",
            ("f->f", "d->d", "F->F", "D->D"),
            "out0 = xsf::log1p(in0)",
            preamble=get_preamble("xsf/log.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(log1p(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("log1pmx")
    )
    def test_log1pmx(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        log1pmx = cupy._core.create_ufunc(
            "cupyx_scipy_special_log1pmx",
            ("f->f", "d->d"),
            "out0 = xsf::log1pmx(in0)",
            preamble=get_preamble("xsf/log.h"),
        )

        x = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(log1pmx(x))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("xlogy")
    )
    def test_xlogy(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        xlogy = cupy._core.create_ufunc(
            "cupyx_scipy_special_xlogy",
            ("ff->f", "dd->d", "FF->F", "DD->D"),
            "out0 = xsf::xlogy(in0, in1)",
            preamble=get_preamble("xsf/log.h"),
        )

        x, y = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(xlogy(x, y))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize(
        "tables_paths", get_tables_for_func("xlog1py")
    )
    def test_xlog1py(self, tables_paths):
        input_path, output_path, tol_path = tables_paths
        xlog1py = cupy._core.create_ufunc(
            "cupyx_scipy_special_xlog1py",
            ("ff->f", "dd->d", "FF->F", "DD->D"),
            "out0 = xsf::xlog1py(in0, in1)",
            preamble=get_preamble("xsf/log.h"),
        )

        x, y = get_cols_as_cupy(input_path)
        out = cupy.asnumpy(xlog1py(x, y))

        desired = get_cols_as_numpy(output_path)
        rtol = get_cols_as_numpy(tol_path)
        assert np.all(
            extended_relative_error(out, desired) <= self._adjust_tol(rtol)
        )

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_gen_harmonic(self, dtype):
        # Reference values from tests/xsf_tests/test_gen_harmonic.cpp
        gen_harmonic = cupy._core.create_ufunc(
            "cupyx_scipy_special_gen_harmonic",
            ("lf->f", "ld->d"),
            "out0 = xsf::gen_harmonic(in0, in1)",
            preamble=get_preamble("xsf/gen_harmonic.h"),
        )

        n = cupy.asarray([1000, 100, 75, -3])
        a = cupy.asarray([2.5, 1.0, -1.5, 1.0], dtype=dtype)
        out = cupy.asnumpy(gen_harmonic(n, a))
        desired = [1.3414661912046497, 5.187377517639621, 19811.38815892374, np.nan]
        np.testing.assert_allclose(out, desired, rtol=16 * np.finfo(dtype).eps)

    @pytest.mark.parametrize("dtype", [np.float32, np.float64])
    def test_normalized_gen_harmonic(self, dtype):
        # Reference values from tests/xsf_tests/test_gen_harmonic.cpp
        normalized_gen_harmonic = cupy._core.create_ufunc(
            "cupyx_scipy_special_normalized_gen_harmonic",
            ("lllf->f", "llld->d"),
            "out0 = xsf::normalized_gen_harmonic(in0, in1, in2, in3)",
            preamble=get_preamble("xsf/gen_harmonic.h"),
        )

        j = cupy.asarray([1, 10, 1])
        k = cupy.asarray([2, 12, 2])
        n = cupy.asarray([3, 16, 1])
        a = cupy.asarray([1.5, -0.5, 1.25], dtype=dtype)
        out = cupy.asnumpy(normalized_gen_harmonic(j, k, n, a))
        desired = [0.8755176866163012, 0.22359306724308234, np.nan]
        np.testing.assert_allclose(out, desired, rtol=16 * np.finfo(dtype).eps)
