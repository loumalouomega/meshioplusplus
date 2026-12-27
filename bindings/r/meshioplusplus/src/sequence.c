/* Multi-file / transient datasets.
 *
 * A sequence is an ordered PLAN over a set of files (or the steps inside one
 * multi-step file), read one step at a time. It owns no mesh, deliberately:
 * caching what it handed out is exactly the accumulation the streaming
 * guarantee forbids, which is why `mio_sequence_read()` returns an OWNED mesh.
 *
 * Its own tag and finalizer, exactly as `mio_mesh` and `mio_xdmf_series` have,
 * so the three can never be passed for one another. A foreign or
 * already-released pointer is an R error, never a dereference. */

#include "mio_r.h"

SEXP mio_r_sequence_tag = NULL;

static void mio_r_sequence_finalizer(SEXP x) {
    mio_sequence *seq = (mio_sequence *)R_ExternalPtrAddr(x);
    if (seq != NULL) {
        mio_sequence_free(seq);
        R_ClearExternalPtr(x);
    }
}

static SEXP wrap_sequence(mio_sequence *seq) {
    return mio_r_wrap_handle(seq, mio_r_sequence_tag, mio_r_sequence_finalizer, "mio_sequence");
}

static mio_sequence *sequence_of(SEXP x) {
    return (mio_sequence *)mio_r_handle(x, mio_r_sequence_tag, "mio_sequence");
}

/* "auto"/"file"/"filename"/"index" -> the C enum. */
static int32_t sequence_time_from(SEXP time_from) {
    const char *s = mio_r_string(time_from, "time_from");
    if (strcmp(s, "auto") == 0)
        return 0;
    if (strcmp(s, "file") == 0)
        return 1;
    if (strcmp(s, "filename") == 0)
        return 2;
    if (strcmp(s, "index") == 0)
        return 3;
    Rf_error("time_from must be \"auto\", \"file\", \"filename\" or \"index\"");
    return 0; /* unreachable */
}

SEXP R_mio_sequence_open(SEXP pattern, SEXP format, SEXP times, SEXP time_from, SEXP sort) {
    mio_sequence_opts opts;
    mio_sequence_opts_init(&opts);
    opts.format = mio_r_opt_string(format);
    opts.time_from = sequence_time_from(time_from);
    opts.sort = (int32_t)mio_r_bool(sort, "sort");

    double *tbuf = NULL;
    R_xlen_t ntimes = 0;
    if (times != R_NilValue) {
        SEXP nums = PROTECT(Rf_coerceVector(times, REALSXP));
        ntimes = Rf_xlength(nums);
        tbuf = REAL(nums);
        opts.times = tbuf;
        opts.num_times = (int64_t)ntimes;
        mio_sequence *seq = mio_sequence_open_ex(mio_r_string(pattern, "pattern"), &opts);
        UNPROTECT(1); /* nums */
        if (seq == NULL)
            mio_r_fail("sequence_open");
        return wrap_sequence(seq);
    }
    mio_sequence *seq = mio_sequence_open_ex(mio_r_string(pattern, "pattern"), &opts);
    if (seq == NULL)
        mio_r_fail("sequence_open");
    return wrap_sequence(seq);
}

SEXP R_mio_sequence_open_list(SEXP paths, SEXP format, SEXP times, SEXP time_from, SEXP sort) {
    if (TYPEOF(paths) != STRSXP || Rf_xlength(paths) == 0) {
        Rf_error("paths must be a non-empty character vector");
    }
    R_xlen_t n = Rf_xlength(paths);
    const char **cpaths = (const char **)R_alloc((size_t)n, sizeof(const char *));
    for (R_xlen_t i = 0; i < n; ++i) {
        cpaths[i] = CHAR(STRING_ELT(paths, i));
    }

    mio_sequence_opts opts;
    mio_sequence_opts_init(&opts);
    opts.format = mio_r_opt_string(format);
    opts.time_from = sequence_time_from(time_from);
    opts.sort = (int32_t)mio_r_bool(sort, "sort");

    if (times != R_NilValue) {
        SEXP nums = PROTECT(Rf_coerceVector(times, REALSXP));
        opts.times = REAL(nums);
        opts.num_times = (int64_t)Rf_xlength(nums);
        mio_sequence *seq = mio_sequence_open_list(cpaths, (int64_t)n, &opts);
        UNPROTECT(1); /* nums */
        if (seq == NULL)
            mio_r_fail("sequence_open_list");
        return wrap_sequence(seq);
    }
    mio_sequence *seq = mio_sequence_open_list(cpaths, (int64_t)n, &opts);
    if (seq == NULL)
        mio_r_fail("sequence_open_list");
    return wrap_sequence(seq);
}

SEXP R_mio_sequence_count(SEXP seq) {
    int64_t n = mio_sequence_count(sequence_of(seq));
    if (n < 0)
        mio_r_fail("sequence_count");
    return Rf_ScalarReal((double)n);
}

SEXP R_mio_sequence_path(SEXP seq, SEXP index) {
    mio_sequence *s = sequence_of(seq);
    int64_t i = (int64_t)mio_r_int(index, "index") - 1; /* R is 1-based */
    int64_t need = mio_sequence_path(s, i, NULL, 0);
    if (need < 0)
        mio_r_fail("sequence_path");
    char *buf = (char *)R_alloc((size_t)need + 1, 1);
    if (mio_sequence_path(s, i, buf, need + 1) < 0)
        mio_r_fail("sequence_path");
    return Rf_mkString(buf);
}

SEXP R_mio_sequence_step(SEXP seq, SEXP index) {
    int64_t k = mio_sequence_step(sequence_of(seq), (int64_t)mio_r_int(index, "index") - 1);
    if (k < 0)
        mio_r_fail("sequence_step");
    return Rf_ScalarReal((double)k);
}

SEXP R_mio_sequence_time(SEXP seq, SEXP index) {
    double t = 0.0;
    mio_r_check(mio_sequence_time(sequence_of(seq), (int64_t)mio_r_int(index, "index") - 1, &t),
                "sequence_time");
    return Rf_ScalarReal(t);
}

SEXP R_mio_sequence_time_source(SEXP seq, SEXP index) {
    int32_t code =
        mio_sequence_time_source(sequence_of(seq), (int64_t)mio_r_int(index, "index") - 1);
    if (code < 0)
        mio_r_fail("sequence_time_source");
    static const char *names[] = {"explicit", "file", "filename", "index"};
    return Rf_mkString(names[code]);
}

SEXP R_mio_sequence_read(SEXP seq, SEXP index) {
    mio_mesh *m = mio_sequence_read(sequence_of(seq), (int64_t)mio_r_int(index, "index") - 1);
    if (m == NULL)
        mio_r_fail("sequence_read");
    return mio_r_wrap_mesh(m);
}

SEXP R_mio_sequence_free(SEXP seq) {
    if (TYPEOF(seq) == EXTPTRSXP && R_ExternalPtrTag(seq) == mio_r_sequence_tag) {
        mio_sequence *s = (mio_sequence *)R_ExternalPtrAddr(seq);
        if (s != NULL) {
            mio_sequence_free(s);
            R_ClearExternalPtr(seq);
        }
    }
    return R_NilValue;
}

SEXP R_mio_sequence_to_timeseries(SEXP seq, SEXP out_path, SEXP out_format, SEXP ascii) {
    /* The transient writer drives XdmfTimeSeriesWriter directly rather than
     * the registry, so `ascii` is the one write option with anywhere to go:
     * it selects XDMF's "XML" data format (no HDF5 needed) over the default
     * "HDF" -- the option a build without HDF5 support (this package's own
     * notebook environment among them, see doc/r.md) needs. */
    if (!mio_r_bool(ascii, "ascii")) {
        mio_r_check(mio_sequence_to_timeseries(sequence_of(seq), mio_r_string(out_path, "out_path"),
                                               mio_r_opt_string(out_format)),
                    "sequence_to_timeseries");
        return R_NilValue;
    }
    mio_write_opts opts;
    mio_write_opts_init(&opts);
    opts.encoding = MIO_ENCODING_ASCII;
    mio_r_check(mio_sequence_to_timeseries_ex(sequence_of(seq), mio_r_string(out_path, "out_path"),
                                              mio_r_opt_string(out_format), &opts),
                "sequence_to_timeseries");
    return R_NilValue;
}

SEXP R_mio_sequence_resample(SEXP seq, SEXP out_path, SEXP out_format, SEXP times,
                             SEXP method, SEXP clamp, SEXP blend_points) {
    if (!Rf_isNumeric(times)) Rf_error("meshio++: times must be numeric");
    SEXP t = PROTECT(Rf_coerceVector(times, REALSXP));
    mio_resample_opts opts;
    mio_resample_opts_init(&opts);
    opts.times = REAL(t);
    opts.num_times = (int64_t)XLENGTH(t);
    opts.method = (int32_t)mio_r_int64(method, "method");
    opts.extrapolate = mio_r_bool(clamp, "clamp");
    opts.blend_points = mio_r_bool(blend_points, "blend_points");
    mio_status st = mio_sequence_resample(sequence_of(seq), mio_r_string(out_path, "out_path"),
                                          mio_r_opt_string(out_format), &opts);
    UNPROTECT(1);
    mio_r_check(st, "sequence_resample");
    return R_NilValue;
}

SEXP R_mio_timeseries_to_sequence(SEXP in_path, SEXP in_format, SEXP out_pattern, SEXP out_format) {
    mio_r_check(mio_timeseries_to_sequence(
                    mio_r_string(in_path, "in_path"), mio_r_opt_string(in_format),
                    mio_r_string(out_pattern, "out_pattern"), mio_r_opt_string(out_format)),
                "timeseries_to_sequence");
    return R_NilValue;
}

SEXP R_mio_sequence_pipeline_run_file(SEXP settings_path) {
    mio_r_check(mio_sequence_pipeline_run_file(mio_r_string(settings_path, "settings_path")),
                "sequence_pipeline_run_file");
    return R_NilValue;
}

SEXP R_mio_sequence_pipeline_run_json(SEXP json_text) {
    mio_r_check(mio_sequence_pipeline_run_json(mio_r_string(json_text, "json_text")),
                "sequence_pipeline_run_json");
    return R_NilValue;
}

// NOLINTBEGIN(misc-use-anonymous-namespace,readability-identifier-naming): a C source, R_mio_*
SEXP R_mio_sequence_pod(SEXP seq, SEXP field, SEXP location, SEXP num_modes, SEXP method,
                        SEXP oversampling, SEXP power_iterations, SEXP seed, SEXP max_snapshots,
                        SEXP subtract_mean, SEXP mass_weighted) {
    mio_sequence_pod_opts opts;
    mio_sequence_pod_opts_init(&opts);
    opts.field = mio_r_string(field, "field");
    opts.location = mio_r_string(location, "location");
    opts.num_modes = mio_r_int64(num_modes, "num_modes");
    opts.method = mio_r_string(method, "method");
    opts.oversampling = mio_r_int64(oversampling, "oversampling");
    opts.power_iterations = mio_r_int64(power_iterations, "power_iterations");
    opts.seed = mio_r_int64(seed, "seed");
    opts.max_snapshots = mio_r_int64(max_snapshots, "max_snapshots");
    opts.subtract_mean = mio_r_bool(subtract_mean, "subtract_mean") ? 1 : 0;
    opts.mass_weighted = mio_r_bool(mass_weighted, "mass_weighted") ? 1 : 0;
    mio_sequence_pod_report rep;
    mio_mesh* out = mio_sequence_pod(sequence_of(seq), &opts, &rep);
    if (out == NULL)
        mio_r_fail("sequence_pod");
    SEXP mo = PROTECT(mio_r_wrap_mesh(out));
    SEXP s_randomized = PROTECT(Rf_ScalarLogical(rep.randomized != 0));
    const char* keys[] = {"mesh",         "num_steps",       "num_modes", "num_reads",
                          "total_energy", "captured_energy", "randomized"};
    const SEXP values[] = {mo, NULL, NULL, NULL, NULL, NULL, s_randomized};
    const double numbers[] = {(double)rep.num_steps, (double)rep.num_modes, (double)rep.num_reads,
                              rep.total_energy, rep.captured_energy};
    SEXP res = mio_r_report_list(7, keys, values, numbers);
    UNPROTECT(2);
    return res;
}

SEXP R_mio_sequence_dmd(SEXP seq, SEXP field, SEXP location, SEXP rank, SEXP tolerance, SEXP delays,
                        SEXP sparsity, SEXP time_step, SEXP method, SEXP oversampling,
                        SEXP power_iterations, SEXP seed, SEXP max_snapshots, SEXP max_directions,
                        SEXP subtract_mean, SEXP mass_weighted) {
    mio_sequence_dmd_opts opts;
    mio_sequence_dmd_opts_init(&opts);
    opts.field = mio_r_string(field, "field");
    opts.location = mio_r_string(location, "location");
    opts.rank = mio_r_int64(rank, "rank");
    opts.tolerance = mio_r_double(tolerance, "tolerance");
    opts.delays = mio_r_int64(delays, "delays");
    opts.sparsity = mio_r_double(sparsity, "sparsity");
    opts.time_step = mio_r_double(time_step, "time_step");
    opts.method = mio_r_string(method, "method");
    opts.oversampling = mio_r_int64(oversampling, "oversampling");
    opts.power_iterations = mio_r_int64(power_iterations, "power_iterations");
    opts.seed = mio_r_int64(seed, "seed");
    opts.max_snapshots = mio_r_int64(max_snapshots, "max_snapshots");
    opts.max_directions = mio_r_int64(max_directions, "max_directions");
    opts.subtract_mean = mio_r_bool(subtract_mean, "subtract_mean") ? 1 : 0;
    opts.mass_weighted = mio_r_bool(mass_weighted, "mass_weighted") ? 1 : 0;
    mio_sequence_dmd_report rep;
    mio_mesh* out = mio_sequence_dmd(sequence_of(seq), &opts, &rep);
    if (out == NULL)
        mio_r_fail("sequence_dmd");
    SEXP mo = PROTECT(mio_r_wrap_mesh(out));

    const char* keys[] = {"mesh",      "num_steps", "rank",    "num_modes",
                          "num_reads", "time_step", "residual"};
    const SEXP values[] = {mo, NULL, NULL, NULL, NULL, NULL, NULL};
    const double numbers[] = {(double)rep.num_steps, (double)rep.rank, (double)rep.num_modes,
                              (double)rep.num_reads, rep.time_step,    rep.residual};
    SEXP res = mio_r_report_list(7, keys, values, numbers);
    UNPROTECT(1);
    return res;
}
// NOLINTEND(misc-use-anonymous-namespace,readability-identifier-naming)
