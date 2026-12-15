import pandas as pd
import streamlit as st

import data_cache
import plots
import ui
from genomealign import benchmark, config, datasets, engine
from genomealign.engine import Workers
from genomealign.fasta import SequenceError

ui.page_header(
    "Laboratory · Parallel performance", "Performance laboratory",
    "Run identical workloads on every engine and compare measured runtime, speedup and parallel "
    "efficiency. Nothing here is estimated: every point is an actual execution.")

ui.note("<b>Speedup</b> = median sequential time ÷ median parallel time. <b>Efficiency</b> = speedup ÷ "
        "workers × 100, where workers = MPI processes × OpenMP threads. Runs are interleaved round-robin "
        "with a rotating order so CPU frequency drift is not charged to one engine.", kind="green")

TABLE_COLUMNS = {"configuration": "Configuration", "processes": "Processes", "threads": "Threads",
                 "workers": "Workers", "repetitions": "Runs", "median_ms": "Median ms", "min_ms": "Min ms",
                 "max_ms": "Max ms", "stdev_ms": "Std dev ms", "median_wall_ms": "Wall ms",
                 "speedup": "Speedup ×", "efficiency_percent": "Efficiency %",
                 "same_result_as_serial": "Same result as serial"}


@st.cache_resource(show_spinner=False, max_entries=24)
def _figures(key: str, theme: str, _summary: pd.DataFrame) -> tuple:
    """Plotly figures are costly to build; recorded runs reuse them per run and theme."""
    return (plots.speedup_lines(_summary, "speedup"), plots.speedup_lines(_summary, "efficiency_percent"),
            plots.runtime_bars(_summary))


def render(summary: pd.DataFrame, raw: pd.DataFrame, hardware: dict, key: str) -> None:
    if summary.empty:
        st.info("No measurements.")
        return
    if "same_result_as_serial" in summary and not summary["same_result_as_serial"].all():
        st.error("Some configurations produced a different alignment score from the sequential engine.")
    best = summary.loc[summary["speedup"].idxmax()] if "speedup" in summary else None
    serial = summary[summary["mode"] == "serial"]
    slower = summary[(summary["mode"] != "serial") & (summary.get("speedup", 1) < 1)]
    ui.tiles([
        ("Workload · " + str(summary["workload"].iloc[0]).replace("synthetic ", "").split(" · ")[0],
         " · ".join(str(summary["workload"].iloc[0]).replace("synthetic ", "").split(" · ")[1:]) or "—", ""),
        ("Sequential median", ui.fmt_ms(float(serial["median_ms"].iloc[0])) if not serial.empty else "—",
         f"{int(serial['repetitions'].iloc[0])} runs" if not serial.empty else ""),
        ("Best speedup", f"{best['speedup']:.2f}×" if best is not None else "—",
         best["configuration"] if best is not None else ""),
        ("Efficiency at best", f"{best['efficiency_percent']:.0f}%" if best is not None else "—",
         f"{int(best['workers'])} workers" if best is not None else ""),
    ], dark_first=True)
    if not slower.empty:
        ui.note("Slower than sequential: " + ", ".join(slower["configuration"]) + ". Parallel start-up, "
                "synchronisation and communication can outweigh the computation on small workloads — "
                "this is reported, not hidden.")
    speedup_fig, efficiency_fig, runtime_fig = _figures(key, ui.theme_name(), summary)
    c1, c2 = st.columns(2, gap="medium")
    c1.plotly_chart(speedup_fig, width="stretch", config={"displayModeBar": False}, key=f"{key}_speedup")
    c2.plotly_chart(efficiency_fig, width="stretch", config={"displayModeBar": False}, key=f"{key}_eff")
    st.plotly_chart(runtime_fig, width="stretch", config={"displayModeBar": False}, key=f"{key}_bars")
    table = summary[[c for c in TABLE_COLUMNS if c in summary]].rename(columns=TABLE_COLUMNS)
    one_decimal = {c: "{:.1f}" for c in ("Median ms", "Min ms", "Max ms", "Std dev ms", "Wall ms")}
    ui.data_table(table.to_dict("records"),
                  numeric=tuple(c for c in table.columns if c not in ("Configuration", "Same result as serial")),
                  formats={**one_decimal, "Speedup ×": "{:.2f}", "Efficiency %": "{:.0f}"},
                  booleans=("Same result as serial",))
    d1, d2, _ = st.columns([1, 1, 2])
    d1.download_button("Summary CSV", summary.to_csv(index=False), f"{key}_summary.csv", "text/csv",
                       width="stretch", key=f"{key}_dl_summary")
    if not raw.empty:
        d2.download_button("Raw measurements CSV", raw.to_csv(index=False), f"{key}_raw.csv", "text/csv",
                           width="stretch", key=f"{key}_dl_raw")
    if hardware:
        with st.expander("Hardware and compiler"):
            st.json(hardware)


recorded, live = st.tabs(["Recorded benchmark results", "Run a benchmark"])



@st.fragment
def recorded_runs() -> None:
    """Switching between recorded runs reruns only this tab."""
    runs = data_cache.saved_runs()
    if not runs:
        ui.note("No recorded runs yet. Generate them with <code>python scripts/benchmark.py</code> or "
                "use the “Run a benchmark” tab.")
    else:
        names = {r["name"]: r for r in runs}
        choice = st.selectbox("Recorded run", list(names), key="perf_run",
                              format_func=lambda n: f"{names[n]['summary']['workload'].iloc[0]} · {n[:15]}")
        run = names[choice]
        hw = run["hardware"]
        st.caption(f"{hw.get('cpu_model', 'unknown CPU')} · {hw.get('available_cpus', '?')} logical CPUs · "
                   f"{hw.get('memory_gb', '?')} GB · {hw.get('cxx', '')} · Open MPI {hw.get('open_mpi', '?')}")
        render(run["summary"], run["raw"], hw, f"rec_{choice}")


with recorded:
    recorded_runs()

with live:
    cpus = config.available_cpus()
    modes = data_cache.available_modes()
    synthetic_sets = [lib.key.split(":", 1)[1] for lib in data_cache.libraries()
                      if lib.kind == datasets.SYNTHETIC]
    with st.container(border=True):
        c1, c2 = st.columns(2, gap="large")
        with c1:
            st.markdown("#### Workload")
            task = st.radio("Task", ["search", "pairwise"], horizontal=True, key="perf_task",
                            format_func=lambda t: "Reference search" if t == "search" else "Pairwise alignment")
            if task == "search":
                if not synthetic_sets:
                    st.error("No synthetic dataset. Generate one: python scripts/generate_dataset.py --standard")
                    st.stop()
                dataset = st.selectbox("Synthetic library (identical for every engine)", synthetic_sets,
                                       index=synthetic_sets.index("len1000") if "len1000" in synthetic_sets else 0,
                                       key="perf_dataset")
                library = datasets.get_library(f"synthetic:{dataset}")
                workload = benchmark.Workload("search", dataset)
                cells = library.total_bases * len(benchmark.synthetic.load_query(dataset)) * 2
                st.caption(f"{library.record_count} references · {library.total_bases:,} bp · both strands · "
                           f"{cells / 1e6:,.0f} M cells per run")
            else:
                length = st.select_slider("Sequence length (both sequences)", [1000, 2000, 3000, 4000, 5000],
                                          3000, key="perf_length")
                workload = benchmark.Workload("pairwise", f"pair{length}", pair_length=length)
                cells = length * length
                st.caption(f"{cells / 1e6:,.0f} M matrix cells per run, full traceback")
            repetitions = st.slider("Measured repetitions", 1, 7, 3, key="perf_reps")
            warmup = st.slider("Warm-up rounds (discarded)", 0, 2, 1, key="perf_warmup")
        with c2:
            st.markdown("#### Engines and workers")
            parallel_modes = [m for m in modes if m != "serial"]
            chosen_modes = st.pills("Parallel engines (Sequential baseline always included)", parallel_modes,
                                    selection_mode="multi", default=parallel_modes, key="perf_modes",
                                    format_func=lambda m: engine.MODE_LABELS[m].replace(" MPI + OpenMP", ""))
            counts = st.pills("Worker counts for OpenMP / MPI", [n for n in (1, 2, 4, 8, 12) if n <= cpus],
                              selection_mode="multi", default=[n for n in (1, 2, 4, 8) if n <= cpus],
                              key="perf_counts")
            hybrid_options = [(p, t) for p, t in ((2, 2), (2, 3), (2, 4), (3, 2), (4, 2), (2, 6), (3, 4), (4, 3))
                              if p * t <= cpus]
            hybrid = st.pills("Hybrid layouts (processes × threads)", hybrid_options, selection_mode="multi",
                              default=[o for o in hybrid_options if o in ((2, 2), (2, 4), (4, 2))],
                              format_func=lambda o: f"{o[0]} × {o[1]}", key="perf_hybrid",
                              disabled="hybrid" not in (chosen_modes or []))
    configs = [Workers("serial")]
    for n in sorted(counts or []):
        if "openmp" in (chosen_modes or []):
            configs.append(Workers("openmp", threads=n))
        if "mpi" in (chosen_modes or []):
            configs.append(Workers("mpi", processes=n))
    if "hybrid" in (chosen_modes or []):
        configs += [Workers("hybrid", threads=t, processes=p) for p, t in (hybrid or [])]
    total_runs = len(configs) * (repetitions + warmup)
    st.caption(f"{len(configs)} configurations × {repetitions + warmup} rounds = {total_runs} executions · "
               f"{cells * total_runs / 1e9:,.1f} G cells in total")
    too_much = cells * total_runs > 6e10
    if too_much:
        st.warning("This plan exceeds the interactive budget of 60 G cells. Reduce repetitions or "
                   "configurations, or run scripts/benchmark.py from a terminal.")
    if repetitions < 3:
        st.caption("Tip: use at least 3 repetitions for a meaningful median.")
    start = st.button("Run benchmark", type="primary", disabled=too_much or len(configs) < 2, key="perf_run_btn")

    if start:
        plan = benchmark.BenchmarkPlan(workload, configs, repetitions=repetitions, warmup=warmup)
        bar = st.progress(0.0, text="Preparing…")

        def progress(done, total, label):
            bar.progress(done / total, text=f"{done}/{total} · {label}")

        try:
            raw = benchmark.run_benchmark(plan, progress)
            summary = benchmark.summarize(raw)
            hardware = data_cache.hardware()
            paths = benchmark.save_results(raw, summary, hardware, tag=f"ui-{workload.task}-{workload.dataset}")
            data_cache.invalidate()
            st.session_state["perf_live"] = {"raw": raw, "summary": summary, "hardware": hardware,
                                             "saved": paths["summary"].name}
        except (SequenceError, engine.EngineError) as error:
            st.error(f"Benchmark failed: {error}")
        bar.empty()

    live_result = st.session_state.get("perf_live")
    if live_result:
        st.caption(f"Saved as results/benchmarks/{live_result['saved']}")
        render(live_result["summary"], live_result["raw"], live_result["hardware"], f"live_{live_result['saved'][:15]}")
