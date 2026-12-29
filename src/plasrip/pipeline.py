"""Full PlasRiP workflow orchestrator.

The pipeline owns one validated reference-database object for the complete
run and reuses it across all query plasmids. Nested modules remain quiet so
the top-level command provides one coherent progress display and one frozen
summary schema.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from .annotate import _write_empty_annotation_hits, run_annotation
from .config import (
    DEFAULT_AMR_OUT,
    DEFAULT_ANNOTATION_SUMMARY_OUT,
    DEFAULT_CORE_SUMMARY_OUT,
    DEFAULT_HOSTRANGE_OUT,
    DEFAULT_HOSTRANGE_SET_OUT,
    DEFAULT_HOSTRANGE_TAXONOMY_OUT,
    DEFAULT_HOSTRANGE_TOP_HITS_OUT,
    DEFAULT_LOG_NAME,
    DEFAULT_MOBILITY_OUT,
    DEFAULT_MPC_HITS_SUFFIX,
    DEFAULT_MPC_OUT,
    DEFAULT_REPLICON_OUT,
    DEFAULT_SUMMARY_OUT,
)
from .core import _mpc_annotation_table, _write_empty_mpc_hits, run_core_analysis
from .database import build_assignment_indexes, load_database, mpc_metadata_lookup
from .schemas import SUMMARY_COLUMNS, empty_summary_df, reorder_columns
from .exceptions import FATAL_ERRORS, batch_failures, record_failures
from .utils.console import (
    run_command,
    print_done,
    print_error,
    print_final_summary,
    print_header,
    print_info,
    print_plasmid_header,
    print_step,
)
from .utils.fasta import validate_unique_ids
from .utils.io import append_tsv, ensure_dir, reset_tsv
from .utils.logging import close_logger, setup_logger


def _norm_plasmid_key(x: object) -> str:
    return Path(str(x)).name if x is not None else ""


def _first_row(df: pd.DataFrame) -> dict:
    if df is None or df.empty:
        return {}
    return df.iloc[0].to_dict()


def _fmt(v: object, default: str = "NA") -> str:
    if v is None:
        return default
    try:
        if pd.isna(v):
            return default
    except Exception:
        pass
    return str(v)


def _shorten(text: object, max_len: int = 90) -> str:
    s = _fmt(text, "")
    if len(s) <= max_len:
        return s
    return s[: max_len - 3] + "..."


def _section_break() -> None:
    sys.stderr.write("\n" + "-" * 70 + "\n")
    sys.stderr.flush()


def build_final_summary(core_summary_df: pd.DataFrame, annotation_summary_df: pd.DataFrame) -> pd.DataFrame:
    left = core_summary_df.copy() if core_summary_df is not None else pd.DataFrame()
    right = annotation_summary_df.copy() if annotation_summary_df is not None else pd.DataFrame()

    if "PLASMID" in left.columns:
        left["PLASMID"] = left["PLASMID"].map(_norm_plasmid_key)
    if "PLASMID" in right.columns:
        right["PLASMID"] = right["PLASMID"].map(_norm_plasmid_key)

    if left.empty and right.empty:
        return empty_summary_df()

    summary = left.merge(right, on="PLASMID", how="left", suffixes=("", "_ann"))
    for col in list(summary.columns):
        if col.endswith("_ann"):
            base = col[:-4]
            if base in summary.columns:
                summary.drop(columns=[col], inplace=True)
            else:
                summary.rename(columns={col: base}, inplace=True)

    return reorder_columns(summary, SUMMARY_COLUMNS, keep_extra=False)


def _reset_pipeline_outputs(out_root: Path, output_all_scores: bool = False) -> None:
    for name in [
        DEFAULT_HOSTRANGE_OUT,
        DEFAULT_HOSTRANGE_TOP_HITS_OUT,
        DEFAULT_HOSTRANGE_TAXONOMY_OUT,
        DEFAULT_HOSTRANGE_SET_OUT,
        DEFAULT_MPC_OUT,
        f"{DEFAULT_MPC_OUT}{DEFAULT_MPC_HITS_SUFFIX}",
        DEFAULT_CORE_SUMMARY_OUT,
        DEFAULT_AMR_OUT,
        DEFAULT_REPLICON_OUT,
        DEFAULT_MOBILITY_OUT,
        DEFAULT_ANNOTATION_SUMMARY_OUT,
        DEFAULT_SUMMARY_OUT,
    ]:
        reset_tsv(out_root / name)
    if output_all_scores:
        from .config import DEFAULT_HOSTRANGE_ALL_SCORES_OUT
        reset_tsv(out_root / DEFAULT_HOSTRANGE_ALL_SCORES_OUT)


def _append_results(results: dict, out_root: Path, output_all_scores: bool = False) -> None:
    append_tsv(results.get("hostrange", pd.DataFrame()), out_root / DEFAULT_HOSTRANGE_OUT)
    append_tsv(results.get("top_hits", pd.DataFrame()), out_root / DEFAULT_HOSTRANGE_TOP_HITS_OUT)
    append_tsv(results.get("taxonomy", pd.DataFrame()), out_root / DEFAULT_HOSTRANGE_TAXONOMY_OUT)
    append_tsv(results.get("set_df", pd.DataFrame()), out_root / DEFAULT_HOSTRANGE_SET_OUT)
    append_tsv(results.get("mpc", pd.DataFrame()), out_root / DEFAULT_MPC_OUT)
    append_tsv(results.get("mpc_hits", pd.DataFrame()), out_root / f"{DEFAULT_MPC_OUT}{DEFAULT_MPC_HITS_SUFFIX}")
    append_tsv(results.get("core_summary", pd.DataFrame()), out_root / DEFAULT_CORE_SUMMARY_OUT)
    append_tsv(results.get("amr", pd.DataFrame()), out_root / DEFAULT_AMR_OUT)
    append_tsv(results.get("replicon", pd.DataFrame()), out_root / DEFAULT_REPLICON_OUT)
    append_tsv(results.get("mobility", pd.DataFrame()), out_root / DEFAULT_MOBILITY_OUT)
    append_tsv(results.get("annotation_summary", pd.DataFrame()), out_root / DEFAULT_ANNOTATION_SUMMARY_OUT)
    append_tsv(results.get("summary", pd.DataFrame()), out_root / DEFAULT_SUMMARY_OUT)
    if output_all_scores and "all_scores" in results:
        from .config import DEFAULT_HOSTRANGE_ALL_SCORES_OUT
        append_tsv(results["all_scores"], out_root / DEFAULT_HOSTRANGE_ALL_SCORES_OUT)


def run_pipeline(
    input_fastas: list[str],
    out_dir: str,
    model_dir: str | None,
    database_dir: str | None,
    topk: int = 10,
    score_delta: float = 0.20,
    tax_level: str = "species",
    range_threshold_narrow: float | None = None,
    range_threshold_broad: float | None = None,
    mpc_threshold: float | None = None,
    mpc_mash: str = "mash",
    mash_k: int | None = None,
    mash_s: int | None = None,
    with_amr: bool = True,
    with_replicon: bool = True,
    with_mobility: bool = True,
    amr_db: str = "ncbi",
    abricate_minid: float | None = None,
    abricate_mincov: float | None = None,
    prodigal_g: int | None = None,
    prodigal_quiet: bool = False,
    macsy_evalue_search: float | None = None,
    macsy_i_evalue_sel: float | None = None,
    macsy_coverage_profile: float | None = None,
    macsy_no_cut_ga: bool = False,
    macsy_force: bool = False,
    models_dir: str | None = None,
    output_all_scores: bool = False,
    cache_dir: str | None = None,
    keep_intermediate: bool = False,
    threads: int = 1,
    overwrite: bool = False,
    log_file: str | None = None,
    quiet: bool = False,
) -> dict:
    validate_unique_ids(input_fastas)
    out_root = ensure_dir(out_dir, overwrite=overwrite)
    logger = setup_logger("plasrip.pipeline", log_file or str(out_root / DEFAULT_LOG_NAME), quiet=True)

    hostrange_frames: list[pd.DataFrame] = []
    top_hit_frames: list[pd.DataFrame] = []
    taxonomy_frames: list[pd.DataFrame] = []
    set_frames: list[pd.DataFrame] = []
    mpc_frames: list[pd.DataFrame] = []
    mpc_hit_frames: list[pd.DataFrame] = []
    core_frames: list[pd.DataFrame] = []
    amr_frames: list[pd.DataFrame] = []
    rep_frames: list[pd.DataFrame] = []
    mob_frames: list[pd.DataFrame] = []
    ann_frames: list[pd.DataFrame] = []
    summary_frames: list[pd.DataFrame] = []
    all_score_frames: list[pd.DataFrame] = []
    total = len(input_fastas)
    completed = 0
    failures: list[str] = []

    try:
        # Resolve and validate the database once for the whole workflow.
        # Reusing these objects avoids re-reading the 64k-plasmid index and
        # MPC/PGG metadata for every query plasmid.
        db = load_database(database_dir, check_sketches=True)
        assignment_indexes = build_assignment_indexes(db)
        mpc_lookup = mpc_metadata_lookup(db)
        mpc_annotation = _mpc_annotation_table(db)

        _reset_pipeline_outputs(out_root, output_all_scores=output_all_scores)
        if not quiet:
            print_header()
            print_info("PlasRiP run started")
            print_info(f"total plasmids : {total}")
            print_info("mode           : per-plasmid workflow")
            print_info(f"database       : {db.database_version} (schema {db.schema_version})")
            print_info(f"MPCs / PGGs    : {len(db.mpc_metadata)} / {len(db.pgg_metadata)}")

        for idx, fasta in enumerate(input_fastas, start=1):
            name = Path(fasta).name
            workdir = out_root / "_per_plasmid" / Path(fasta).stem
            workdir.mkdir(parents=True, exist_ok=True)

            if not quiet:
                sys.stderr.write("\n")
                sys.stderr.flush()
                print_plasmid_header(idx, total, fasta)
            logger.info("Start plasmid: %s", fasta)

            try:
                core_results = run_core_analysis(
                    input_fastas=[fasta],
                    model_dir=model_dir,
                    database_dir=str(db.root),
                    out_dir=str(workdir / "core"),
                    topk=topk,
                    score_delta=score_delta,
                    tax_level=tax_level,
                    range_threshold_narrow=range_threshold_narrow,
                    range_threshold_broad=range_threshold_broad,
                    mpc_threshold=mpc_threshold,
                    mpc_mash=mpc_mash,
                    mash_k=mash_k,
                    mash_s=mash_s,
                    output_all_scores=output_all_scores,
                    cache_dir=str(workdir / "cache" / "core") if cache_dir else None,
                    keep_intermediate=keep_intermediate,
                    threads=threads,
                    overwrite=True,
                    log_file=None,
                    quiet=True,
                    show_header=False,
                    _database=db,
                    _assignment_indexes=assignment_indexes,
                    _mpc_meta_lookup=mpc_lookup,
                    _mpc_annotation=mpc_annotation,
                )
                core_summary = core_results.get("core_summary", pd.DataFrame())
                core_errors = batch_failures(core_summary, f"{name} :: no core summary rows produced")
                core_row = _first_row(core_summary)

                if not quiet and not core_errors:
                    print_step(name, "Host-range prediction")
                    print_done(f"top1                  : {_fmt(core_row.get('Predicted_host_top1'))}")
                    print_done(f"host set size         : {_fmt(core_row.get('Predicted_host_set_size'))}")
                    print_done(f"range class           : {_fmt(core_row.get('Predicted_host_range_class'))}")
                    print_info(f"score delta           : {score_delta}")
                    _section_break()

                    print_step(name, "MPC assignment")
                    print_done(f"MPC                   : {_fmt(core_row.get('MPC'))}")
                    print_done(f"PGG                   : {_fmt(core_row.get('PGG_ID'))}")
                    print_info(f"PGG status            : {_fmt(core_row.get('PGG_assignment_status'))}")
                    print_done(f"assignment method     : {_fmt(core_row.get('MPC_assignment_method'))}")
                    print_done(f"MPC hits              : {_fmt(core_row.get('MPC_candidate_hits'))}")
                    print_info(f"closest rep dist      : {_fmt(core_row.get('MPC_closest_rep_dist'))}")
                    _section_break()

                ann_results = run_annotation(
                    input_fastas=[fasta],
                    out_dir=str(workdir / "annotate"),
                    with_amr=with_amr,
                    with_replicon=with_replicon,
                    with_mobility=with_mobility,
                    amr_db=amr_db,
                    abricate_minid=abricate_minid,
                    abricate_mincov=abricate_mincov,
                    prodigal_g=prodigal_g,
                    prodigal_quiet=prodigal_quiet,
                    macsy_evalue_search=macsy_evalue_search,
                    macsy_i_evalue_sel=macsy_i_evalue_sel,
                    macsy_coverage_profile=macsy_coverage_profile,
                    macsy_no_cut_ga=macsy_no_cut_ga,
                    macsy_force=macsy_force,
                    models_dir=models_dir,
                    threads=threads,
                    overwrite=True,
                    log_file=None,
                    quiet=True,
                    show_header=False,
                )
                ann_summary = ann_results.get("annotation_summary", pd.DataFrame())
                ann_errors = batch_failures(
                    ann_summary, f"{name} :: no annotation summary rows produced"
                    if with_amr or with_replicon or with_mobility else None,
                )
                ann_row = _first_row(ann_summary)

                if not quiet and not ann_errors:
                    print_step(name, "AMR detection")
                    print_done(f"AMR hits              : {_fmt(ann_row.get('AMR_hits'))}")
                    genes = _shorten(ann_row.get("AMR_genes"), max_len=90)
                    if genes:
                        print_info(f"AMR genes             : {genes}")
                    _section_break()

                    print_step(name, "Replicon typing")
                    print_done(f"replicon hits         : {_fmt(ann_row.get('REPLICON_hits'))}")
                    rep_genes = _shorten(ann_row.get("REPLICON_genes"), max_len=90)
                    if rep_genes:
                        print_info(f"replicon genes        : {rep_genes}")
                    _section_break()

                    print_step(name, "Mobility prediction")
                    print_done(f"mobility class        : {_fmt(ann_row.get('MOB'))}")
                    _section_break()

                results = {**core_results, **ann_results}
                results["summary"] = build_final_summary(
                    core_results.get("core_summary", pd.DataFrame()),
                    ann_results.get("annotation_summary", pd.DataFrame()),
                )

                _append_results(results, out_root, output_all_scores=output_all_scores)

                hostrange_frames.append(results.get("hostrange", pd.DataFrame()))
                top_hit_frames.append(results.get("top_hits", pd.DataFrame()))
                taxonomy_frames.append(results.get("taxonomy", pd.DataFrame()))
                set_frames.append(results.get("set_df", pd.DataFrame()))
                mpc_frames.append(results.get("mpc", pd.DataFrame()))
                mpc_hit_frames.append(results.get("mpc_hits", pd.DataFrame()))
                core_frames.append(results.get("core_summary", pd.DataFrame()))
                amr_frames.append(results.get("amr", pd.DataFrame()))
                rep_frames.append(results.get("replicon", pd.DataFrame()))
                mob_frames.append(results.get("mobility", pd.DataFrame()))
                ann_frames.append(results.get("annotation_summary", pd.DataFrame()))
                summary_frames.append(results.get("summary", pd.DataFrame()))
                if output_all_scores and "all_scores" in results:
                    all_score_frames.append(results["all_scores"])

                if core_errors or ann_errors:
                    failures.append(" / ".join(core_errors + ann_errors))
                    logger.error("%s", failures[-1])
                    if not quiet:
                        print_error(failures[-1])
                else:
                    completed += 1
                if not quiet and not (core_errors or ann_errors):
                    print_step(name, "Final summary")
                    print_done("core summary          : appended")
                    print_done("annotation summary    : appended")
                    print_done("final summary         : appended")
                    sys.stderr.write("\n")
                    sys.stderr.flush()
            except FATAL_ERRORS:
                logger.exception("Fatal error while processing %s", fasta)
                raise
            except Exception as exc:
                failures.append(f"{name} :: {exc}")
                logger.exception("Failed plasmid: %s", fasta)
                if not quiet:
                    print_error(f"{name} :: {exc}")
                continue

        if not quiet:
            print_final_summary(total=total, completed=completed, failed=len(failures), out_dir=out_root)

        output = {
            "hostrange": pd.concat(hostrange_frames, ignore_index=True) if hostrange_frames else pd.DataFrame(),
            "top_hits": pd.concat(top_hit_frames, ignore_index=True) if top_hit_frames else pd.DataFrame(),
            "taxonomy": pd.concat(taxonomy_frames, ignore_index=True) if taxonomy_frames else pd.DataFrame(),
            "set_df": pd.concat(set_frames, ignore_index=True) if set_frames else pd.DataFrame(),
            "mpc": pd.concat(mpc_frames, ignore_index=True) if mpc_frames else pd.DataFrame(),
            "mpc_hits": pd.concat(mpc_hit_frames, ignore_index=True) if mpc_hit_frames else pd.DataFrame(),
            "core_summary": pd.concat(core_frames, ignore_index=True) if core_frames else pd.DataFrame(),
            "amr": pd.concat(amr_frames, ignore_index=True) if amr_frames else pd.DataFrame(),
            "replicon": pd.concat(rep_frames, ignore_index=True) if rep_frames else pd.DataFrame(),
            "mobility": pd.concat(mob_frames, ignore_index=True) if mob_frames else pd.DataFrame(),
            "annotation_summary": pd.concat(ann_frames, ignore_index=True) if ann_frames else pd.DataFrame(),
            "summary": pd.concat(summary_frames, ignore_index=True) if summary_frames else empty_summary_df(),
            "all_scores": pd.concat(all_score_frames, ignore_index=True) if all_score_frames else pd.DataFrame(),
        }
        _write_empty_mpc_hits(output, out_root)
        _write_empty_annotation_hits(output, out_root)
        record_failures(output["summary"], failures)
        return output
    finally:
        close_logger(logger)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the full PlasRiP workflow")
    parser.add_argument("-i", "--input", nargs="+", required=True)
    parser.add_argument("--model-dir", required=False, default=None)
    parser.add_argument("--database", default=None, help="Reference database directory (or set PLASRIP_DATABASE)")
    parser.add_argument("-o", "--out-dir", required=True)
    parser.add_argument("--topk", type=int, default=10)
    parser.add_argument("--score-delta", type=float, default=0.20)
    parser.add_argument("--tax-level", choices=["species", "genus", "family"], default="species")
    parser.add_argument("--range-threshold-narrow", type=float, default=None)
    parser.add_argument("--range-threshold-broad", type=float, default=None)
    parser.add_argument("--mpc-threshold", type=float, default=None, help="Default: database manifest cutoff")
    parser.add_argument("--mpc-mash", default="mash")
    parser.add_argument("--mash-k", type=int, default=None)
    parser.add_argument("--mash-sketch-size", dest="mash_s", type=int, default=None)
    parser.add_argument("--with-amr", dest="with_amr", action="store_true", default=True)
    parser.add_argument("--no-amr", dest="with_amr", action="store_false")
    parser.add_argument("--with-replicon", dest="with_replicon", action="store_true", default=True)
    parser.add_argument("--no-replicon", dest="with_replicon", action="store_false")
    parser.add_argument("--with-mobility", dest="with_mobility", action="store_true", default=True)
    parser.add_argument("--no-mobility", dest="with_mobility", action="store_false")
    parser.add_argument("--amr-db", default="ncbi")
    parser.add_argument("--abricate-minid", type=float, default=None)
    parser.add_argument("--abricate-mincov", type=float, default=None)
    parser.add_argument("--prodigal-g", type=int, default=None)
    parser.add_argument("--prodigal-quiet", action="store_true")
    parser.add_argument("--macsy-evalue-search", type=float, default=None)
    parser.add_argument("--macsy-i-evalue-sel", type=float, default=None)
    parser.add_argument("--macsy-coverage-profile", type=float, default=None)
    parser.add_argument("--macsy-no-cut-ga", action="store_true")
    parser.add_argument("--macsy-force", action="store_true")
    parser.add_argument("--models-dir", default=None)
    parser.add_argument("--output-all-scores", action="store_true")
    parser.add_argument("--cache-dir", default=None)
    parser.add_argument("--keep-intermediate", action="store_true")
    parser.add_argument("-t", "--threads", type=int, default=1)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--log-file", default=None)
    parser.add_argument("--quiet", action="store_true")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    return run_command(
        run_pipeline, "summary",
        input_fastas=args.input,
        out_dir=args.out_dir,
        model_dir=args.model_dir,
        database_dir=args.database,
        topk=args.topk,
        score_delta=args.score_delta,
        tax_level=args.tax_level,
        range_threshold_narrow=args.range_threshold_narrow,
        range_threshold_broad=args.range_threshold_broad,
        mpc_threshold=args.mpc_threshold,
        mpc_mash=args.mpc_mash,
        mash_k=args.mash_k,
        mash_s=args.mash_s,
        with_amr=args.with_amr,
        with_replicon=args.with_replicon,
        with_mobility=args.with_mobility,
        amr_db=args.amr_db,
        abricate_minid=args.abricate_minid,
        abricate_mincov=args.abricate_mincov,
        prodigal_g=args.prodigal_g,
        prodigal_quiet=args.prodigal_quiet,
        macsy_evalue_search=args.macsy_evalue_search,
        macsy_i_evalue_sel=args.macsy_i_evalue_sel,
        macsy_coverage_profile=args.macsy_coverage_profile,
        macsy_no_cut_ga=args.macsy_no_cut_ga,
        macsy_force=args.macsy_force,
        models_dir=args.models_dir,
        output_all_scores=args.output_all_scores,
        cache_dir=args.cache_dir,
        keep_intermediate=args.keep_intermediate,
        threads=args.threads,
        overwrite=args.overwrite,
        log_file=args.log_file,
        quiet=args.quiet,
    )


if __name__ == "__main__":
    raise SystemExit(main())
