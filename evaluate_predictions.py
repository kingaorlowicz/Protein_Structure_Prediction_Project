#!/usr/bin/env python3
"""
Ewaluacja przewidywanych struktur białek względem struktur referencyjnych (PDB / AFDB).

Zintegrowane narzędzia zewnętrzne:
  - TM-score (https://zhanggroup.org/TM-score/): oblicza RMSD, TM_score oraz GDT_TS
  - OpenStructure (https://openstructure.org/): oblicza lDDT w trybie CA-only (bb_only=True)

Wynik zapisywany jest do pliku CSV o kolumnach:
  proteinID,RMSD,TM_score,GDT_TS,lDDT

Na systemach Linux/macOS narzędzia wywoływane są bezpośrednio. Na systemie Windows
skrypt automatycznie korzysta ze środowiska WSL (Ubuntu), jeśli narzędzia nie są
zainstalowane natywnie.
"""

import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

from dummy_predictor import BATCH_SIZE, MAX_LENGTH, SEED, generate_predictions, read_fasta
from prepare_references import DATA_DIR, prepare_references

# Domyślne ustawienia (można zmienić tutaj lub przekazać flagami CLI)
SPLIT = "test"                                  # "test" | "eval" | "train"
FASTA_DIR = Path("fasta")
PREDICTIONS_ROOT = Path("predictions")
REFERENCES_ROOT = Path("data/references")
RESULTS_DIR = Path("results")
LIMIT = None                                    # None = wszystkie białka ze splitu
WORKERS = 8


# Skrypt roboczy uruchamiany wewnątrz interpretera Python pakietu OpenStructure (ost).
# Wywołuje oficjalną binarkę TMscore oraz klasę ost.mol.alg.lddt.lDDTScorer(bb_only=True).
_OST_BATCH_WORKER_CODE = r'''
import concurrent.futures
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

from ost import io
import ost
from ost.mol.alg import lddt

RMSD_RE = re.compile(r"RMSD of\s+the common residues\s*=\s*([0-9.]+)")
TMSCORE_RE = re.compile(r"^TM-score\s*=\s*([0-9.]+)", re.MULTILINE)
GDT_TS_RE = re.compile(r"GDT-TS-score\s*=\s*([0-9.]+)")


def find_tmscore(explicit_bin=None):
    candidates = []
    if explicit_bin:
        candidates.append(explicit_bin)
    which_bin = shutil.which("TMscore")
    if which_bin:
        candidates.append(which_bin)
    candidates.append(str(Path.home() / ".local" / "bin" / "TMscore"))
    for cand in candidates:
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    raise FileNotFoundError(
        "Nie znaleziono programu TMscore. Uruchom: wsl bash setup_eval_tools_wsl.sh (Windows) "
        "lub bash setup_eval_tools_wsl.sh (Linux)."
    )


def run_tmscore_one(tmscore_bin, pred_pdb, ref_pdb):
    proc = subprocess.run(
        [tmscore_bin, pred_pdb, ref_pdb],
        capture_output=True,
        text=True,
        check=False,
    )
    out = proc.stdout
    m_rmsd = RMSD_RE.search(out)
    m_tm = TMSCORE_RE.search(out)
    m_gdt = GDT_TS_RE.search(out)
    if not (m_rmsd and m_tm and m_gdt):
        raise RuntimeError(
            f"Nie udało się odczytać metryk TM-score dla {pred_pdb} vs {ref_pdb}.\n"
            f"Kod wyjścia: {proc.returncode}\nSTDOUT:\n{out}\nSTDERR:\n{proc.stderr}"
        )
    return (
        float(m_rmsd.group(1)),
        float(m_tm.group(1)),
        float(m_gdt.group(1)),
    )


def compute_lddt_ca_one(pred_pdb, ref_pdb):
    # Wyciszamy logi informacyjne OpenStructure podczas wczytywania setek plików PDB
    ost.PushVerbosityLevel(ost.LogLevel.Error)
    try:
        ref_ent = io.LoadPDB(ref_pdb)
        pred_ent = io.LoadPDB(pred_pdb)
        # bb_only=True w OpenStructure oznacza ewaluację wyłącznie na atomach CA (CA-only) dla białek
        scorer = lddt.lDDTScorer(ref_ent, bb_only=True)
        global_lddt, _ = scorer.lDDT(pred_ent, check_resnames=False)
    finally:
        ost.PopVerbosityLevel()

    if global_lddt is None:
        raise RuntimeError(f"OpenStructure lDDTScorer zwrócił None dla {pred_pdb} vs {ref_pdb}")
    return float(global_lddt)


def main():
    job_path = Path(sys.argv[1])
    out_path = Path(sys.argv[2])
    payload = json.loads(job_path.read_text(encoding="utf-8"))

    tmscore_bin = find_tmscore(payload.get("tmscore_bin"))
    workers = max(1, int(payload.get("workers", 4)))
    items = payload["items"]

    # 1. Równoległe obliczenie RMSD, TM-score i GDT_TS za pomocą oficjalnego programu TM-score
    def _tm_task(item):
        return item["protein_id"], run_tmscore_one(tmscore_bin, item["pred"], item["ref"])

    tm_results = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for pid, vals in pool.map(_tm_task, items):
            tm_results[pid] = vals

    # 2. Obliczenie lDDT (CA-only) w OpenStructure
    rows = []
    for item in items:
        pid = item["protein_id"]
        rmsd_val, tm_val, gdt_val = tm_results[pid]
        lddt_val = compute_lddt_ca_one(item["pred"], item["ref"])
        rows.append({
            "proteinID": pid,
            "RMSD": rmsd_val,
            "TM_score": tm_val,
            "GDT_TS": gdt_val,
            "lDDT": lddt_val,
        })

    out_path.write_text(json.dumps({"rows": rows}, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
'''


def _safe_id(protein_id):
    return "".join(ch if ch.isalnum() else "_" for ch in protein_id)[:80]


def _to_wsl_path(win_path):
    """Konwertuje ścieżkę Windows (np. C:\\Users\\...) na ścieżkę WSL (/mnt/c/Users/...)."""
    resolved = Path(win_path).resolve()
    posix = resolved.as_posix()
    if len(posix) >= 3 and posix[1:3] == ":/":
        drive = posix[0].lower()
        rest = posix[3:]
        return f"/mnt/{drive}/{rest}"
    raise ValueError(f"Nie można skonwertować ścieżki na format WSL: {resolved}")


def _detect_native_ost_python():
    """Sprawdza, czy OpenStructure jest dostępne natywnie (Linux / macOS / aktywne środowisko Conda)."""
    try:
        import ost  # noqa: F401
        return sys.executable
    except ImportError:
        pass

    ost_cmd = shutil.which("ost")
    if ost_cmd:
        candidate_py = Path(ost_cmd).resolve().parent / "python"
        if candidate_py.exists():
            return str(candidate_py)

    home_ost_py = Path.home() / ".local" / "share" / "mamba" / "envs" / "ost" / "bin" / "python"
    if home_ost_py.exists():
        return str(home_ost_py)

    return None


def _resolve_prediction_files(records, predictions_dir):
    """Dopasowuje identyfikatory białek do plików PDB wygenerowanych przez predyktor."""
    predictions_dir = Path(predictions_dir)
    matched = []
    missing = []

    for index, (protein_id, _) in enumerate(records, start=1):
        safe = _safe_id(protein_id)
        candidates = [
            predictions_dir / f"{protein_id}.pdb",
            predictions_dir / f"{index:05d}_{safe}.pdb",
        ]
        found = next((p for p in candidates if p.exists()), None)
        if found is None:
            glob_hits = sorted(predictions_dir.glob(f"*_{safe}.pdb"))
            if glob_hits:
                found = glob_hits[0]

        if found is None:
            missing.append(protein_id)
        else:
            matched.append((protein_id, found))

    return matched, missing


def run_evaluation_backend(pairs, work_dir, workers=WORKERS, tmscore_bin=None):
    """Uruchamia obliczenia TM-score i OpenStructure (natywnie lub przez WSL na Windowsie)."""
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    worker_script = work_dir / "_ost_eval_worker.py"
    job_file = work_dir / "_eval_job.json"
    out_file = work_dir / "_eval_out.json"

    worker_script.write_text(_OST_BATCH_WORKER_CODE, encoding="utf-8")
    native_ost_py = _detect_native_ost_python()

    try:
        if native_ost_py is not None:
            payload = {
                "workers": workers,
                "tmscore_bin": tmscore_bin,
                "items": [
                    {"protein_id": pid, "pred": str(pred.resolve()), "ref": str(ref.resolve())}
                    for pid, pred, ref in pairs
                ],
            }
            job_file.write_text(json.dumps(payload), encoding="utf-8")
            cmd = [native_ost_py, str(worker_script.resolve()), str(job_file.resolve()), str(out_file.resolve())]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        elif os.name == "nt" and shutil.which("wsl"):
            payload = {
                "workers": workers,
                "tmscore_bin": tmscore_bin,
                "items": [
                    {"protein_id": pid, "pred": _to_wsl_path(pred), "ref": _to_wsl_path(ref)}
                    for pid, pred, ref in pairs
                ],
            }
            job_file.write_text(json.dumps(payload), encoding="utf-8")
            wsl_worker = _to_wsl_path(worker_script)
            wsl_job = _to_wsl_path(job_file)
            wsl_out = _to_wsl_path(out_file)

            # Uruchamiamy skrypt w Pythonie środowiska OpenStructure wewnątrz WSL
            runner_sh = work_dir / "_run_in_wsl.sh"
            runner_sh.write_text(
                "#!/usr/bin/env bash\n"
                "set -euo pipefail\n"
                'OST_PY="$HOME/.local/share/mamba/envs/ost/bin/python"\n'
                'if [ ! -x "$OST_PY" ]; then\n'
                '    if command -v ost >/dev/null 2>&1; then\n'
                '        OST_PY="$(dirname "$(readlink -f "$(command -v ost)")")/python"\n'
                "    fi\n"
                "fi\n"
                'if [ ! -x "$OST_PY" ]; then\n'
                '    echo "Brak zainstalowanego OpenStructure w WSL. Uruchom: wsl bash setup_eval_tools_wsl.sh" >&2\n'
                "    exit 1\n"
                "fi\n"
                f'"$OST_PY" "{wsl_worker}" "{wsl_job}" "{wsl_out}"\n',
                encoding="utf-8",
                newline="\n",
            )
            cmd = ["wsl", "bash", _to_wsl_path(runner_sh)]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            runner_sh.unlink(missing_ok=True)
        else:
            raise RuntimeError(
                "Nie wykryto pakietu OpenStructure (ost) ani środowiska WSL. "
                "Na Windowsie zainstaluj narzędzia w WSL poleceniem: wsl bash setup_eval_tools_wsl.sh"
            )

        if proc.returncode != 0:
            raise RuntimeError(
                f"Błąd podczas wywołania narzędzi ewaluacyjnych (kod {proc.returncode}):\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )

        result_data = json.loads(out_file.read_text(encoding="utf-8"))
        return result_data["rows"]
    finally:
        worker_script.unlink(missing_ok=True)
        job_file.unlink(missing_ok=True)
        out_file.unlink(missing_ok=True)
        try:
            work_dir.rmdir()
        except OSError:
            pass


def save_metrics_csv(rows, output_csv):
    """Zapisuje cztery metryki ewaluacyjne do pliku CSV o wymaganym nagłówku."""
    output_csv = Path(output_csv)
    output_csv.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = ["proteinID", "RMSD", "TM_score", "GDT_TS", "lDDT"]
    with output_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "proteinID": row["proteinID"],
                "RMSD": f"{row['RMSD']:.4f}",
                "TM_score": f"{row['TM_score']:.4f}",
                "GDT_TS": f"{row['GDT_TS']:.4f}",
                "lDDT": f"{row['lDDT']:.4f}",
            })


def print_summary(rows, split, output_csv):
    """Wypisuje podsumowanie statystyczne obliczonych metryk."""
    print(f"\nPodsumowanie ewaluacji ({split}, n={len(rows)}):")
    for col in ("RMSD", "TM_score", "GDT_TS", "lDDT"):
        vals = [r[col] for r in rows]
        mean_v = statistics.fmean(vals)
        med_v = statistics.median(vals)
        print(f"  {col:8s} | średnia = {mean_v:8.4f} | mediana = {med_v:8.4f} | min = {min(vals):8.4f} | max = {max(vals):8.4f}")
    print(f"\nZapisano wyniki CSV: {Path(output_csv).resolve()}")


def evaluate_split(
    split=SPLIT,
    fasta_file=None,
    predictions_dir=None,
    references_dir=None,
    data_dir=DATA_DIR,
    output_csv=None,
    limit=LIMIT,
    workers=WORKERS,
    auto_prepare=True,
    tmscore_bin=None,
):
    """Przeprowadza pełną ewaluację struktur przewidywanych względem referencyjnych."""
    fasta_path = Path(fasta_file) if fasta_file is not None else FASTA_DIR / f"{split}.fasta"
    pred_dir = Path(predictions_dir) if predictions_dir is not None else PREDICTIONS_ROOT / split
    ref_dir = Path(references_dir) if references_dir is not None else REFERENCES_ROOT / split
    csv_path = Path(output_csv) if output_csv is not None else RESULTS_DIR / f"{split}_metrics.csv"

    records = read_fasta(fasta_path)
    if limit is not None:
        records = records[:limit]

    # Krok 1: sprawdzenie / wygenerowanie przewidywanych modeli strukturalnych (Meeting 3)
    matched_preds, missing_preds = _resolve_prediction_files(records, pred_dir)
    if missing_preds:
        if not auto_prepare:
            raise FileNotFoundError(
                f"Brak {len(missing_preds)} plików predykcji w {pred_dir} (np. {missing_preds[0]})."
            )
        print(f"Brak gotowych predykcji dla {len(missing_preds)}/{len(records)} białek w {pred_dir} — generuję przez dummy_predictor...")
        generate_predictions(
            fasta_file=fasta_path,
            output_dir=pred_dir,
            batch_size=BATCH_SIZE,
            max_length=MAX_LENGTH,
            limit=limit,
            seed=SEED,
            overwrite=True,
        )
        matched_preds, missing_preds = _resolve_prediction_files(records, pred_dir)
        if missing_preds:
            raise FileNotFoundError(f"Nadal brakuje predykcji dla: {missing_preds[:5]}")

    # Krok 2: sprawdzenie / przygotowanie struktur referencyjnych PDB/AFDB (Meeting 2)
    missing_refs = [pid for pid, _ in records if not (ref_dir / f"{pid}.pdb").exists()]
    if missing_refs:
        if not auto_prepare:
            raise FileNotFoundError(
                f"Brak {len(missing_refs)} struktur referencyjnych w {ref_dir} (np. {missing_refs[0]})."
            )
        prepare_references(
            split=split,
            fasta_file=fasta_path,
            data_dir=data_dir,
            output_dir=ref_dir,
            limit=limit,
            workers=workers,
            overwrite=False,
        )

    pairs = [(pid, pred_path, ref_dir / f"{pid}.pdb") for pid, pred_path in matched_preds]
    print(f"Porównuję {len(pairs)} struktur ({split}) przy użyciu TM-score oraz OpenStructure (CA-only lDDT)...")

    tmp_work_dir = RESULTS_DIR / f".tmp_eval_{split}"
    rows = run_evaluation_backend(
        pairs=pairs,
        work_dir=tmp_work_dir,
        workers=workers,
        tmscore_bin=tmscore_bin,
    )

    save_metrics_csv(rows, csv_path)
    print_summary(rows, split, csv_path)
    return rows


def _parse_limit(value):
    if value is None or str(value).lower() in ("none", "all"):
        return None
    return int(value)


def main():
    parser = argparse.ArgumentParser(
        description="Oblicza RMSD, TM_score, GDT_TS (TM-score) oraz CA-only lDDT (OpenStructure) i zapisuje CSV."
    )
    parser.add_argument("--split", choices=("test", "eval", "train"), default=SPLIT, help="Zbiór do ewaluacji.")
    parser.add_argument("--fasta", type=Path, default=None, help="Opcjonalna ścieżka do pliku FASTA.")
    parser.add_argument("--predictions-dir", type=Path, default=None, help="Folder z przewidywanymi plikami PDB.")
    parser.add_argument("--references-dir", type=Path, default=None, help="Folder ze strukturami referencyjnymi PDB.")
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR, help="Folder z surowymi plikami .cif (data/).")
    parser.add_argument("--output-csv", type=Path, default=None, help="Ścieżka wyjściowa pliku CSV.")
    parser.add_argument(
        "--limit",
        type=_parse_limit,
        default=LIMIT,
        help="Liczba białek do ewaluacji lub 'all'/'None' dla całego splitu.",
    )
    parser.add_argument("--workers", type=int, default=WORKERS, help="Liczba równoległych wątków dla TM-score.")
    parser.add_argument(
        "--no-auto-prepare",
        action="store_true",
        help="Wyłącz automatyczne generowanie brakujących predykcji lub referencji.",
    )
    parser.add_argument("--tmscore-bin", type=str, default=None, help="Opcjonalna ścieżka do binarki TMscore.")
    args = parser.parse_args()

    evaluate_split(
        split=args.split,
        fasta_file=args.fasta,
        predictions_dir=args.predictions_dir,
        references_dir=args.references_dir,
        data_dir=args.data_dir,
        output_csv=args.output_csv,
        limit=args.limit,
        workers=args.workers,
        auto_prepare=not args.no_auto_prepare,
        tmscore_bin=args.tmscore_bin,
    )


if __name__ == "__main__":
    main()
