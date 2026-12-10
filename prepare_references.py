#!/usr/bin/env python3
"""
Przygotowanie referencyjnych struktur ground-truth (PDB oraz AFDB z Meeting 2)
do porównania z przewidywanymi modelami strukturalnymi (Meeting 3).

Dla każdego białka w wybranym splicie (test / eval / train):
  - dla wpisów PDB (<ENTRY>_<ENTITY>): odczytuje wybrany łańcuch z wyciętego
    pliku chains/<split>/<ID>.cif oraz kanoniczne indeksy reszt (_atom_site.label_seq_id)
    ze struktury structures/<split>/pdb/<ENTRY>.cif (pierwszy model NMR, bez ligandów
    HETATM spoza polimeru i bez zduplikowanych konformacji altloc),
  - dla modeli AlphaFold DB (AF_AF<ACC><F>_1): odczytuje model
    structures/<split>/af/AF-<ACC>-<F>-model_v6.cif,
  - mapuje pozycje C-alpha bezpośrednio na kanoniczną numerację sekwencji FASTA (1..N)
    w pojedynczym łańcuchu 'A' i zapisuje ustandaryzowany plik PDB:
    data/references/<split>/<proteinID>.pdb.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re

from dummy_predictor import AA3, read_fasta

SPLIT = "test"
FASTA_DIR = Path("fasta")
DATA_DIR = Path("data")
OUTPUT_ROOT = Path("data/references")
AF_VERSION = "v6"
WORKERS = 8

AF_RE = re.compile(r"^AF_AF(.+?)(F\d+)_\d+$")
CIF_TOKEN_RE = re.compile(r"'[^']*'|\"[^\"]*\"|\S+")

AA3_TO_1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M",
}


def _tokenize_cif_line(line):
    if "'" not in line and '"' not in line:
        return line.split()
    return [tok[1:-1] if len(tok) >= 2 and tok[0] == tok[-1] and tok[0] in ("'", '"') else tok
            for tok in CIF_TOKEN_RE.findall(line)]


def _iter_atom_site_rows(cif_path):
    """Strumieniowo odczytuje wiersze tabeli _atom_site z pliku mmCIF."""
    with Path(cif_path).open("r", encoding="utf-8", errors="replace") as handle:
        in_loop = False
        cols = []
        idx = {}
        pending = []

        for raw_line in handle:
            s = raw_line.strip()
            if not s:
                continue

            if s == "loop_":
                if cols:
                    break
                in_loop = True
                cols = []
                continue

            if in_loop and s.startswith("_atom_site."):
                cols.append(s.split()[0])
                continue

            if in_loop and not cols:
                if s.startswith("_"):
                    in_loop = False
                continue

            if cols:
                if s.startswith("#") or s.startswith("_") or s == "loop_":
                    break
                tokens = _tokenize_cif_line(s)
                if pending:
                    pending.extend(tokens)
                    if len(pending) < len(cols):
                        continue
                    tokens, pending = pending, []
                elif len(tokens) < len(cols):
                    pending = tokens
                    continue

                if not idx:
                    idx = {name: pos for pos, name in enumerate(cols)}
                yield idx, tokens


def _resolve_storage_roots(data_dir=DATA_DIR):
    """Obsługuje zarówno układ data/structures i data/chains, jak i ./structures i ./chains."""
    data_dir = Path(data_dir)
    structures_root = data_dir / "structures"
    chains_root = data_dir / "chains"

    if not structures_root.exists() and Path("structures").exists():
        structures_root = Path("structures")
    if not chains_root.exists() and Path("chains").exists():
        chains_root = Path("chains")

    return structures_root, chains_root


def _detect_selected_chain(chain_cif_path):
    """Odczytuje identyfikator auth_asym_id wyciętego łańcucha z Meeting 2."""
    if not chain_cif_path.exists():
        return None
    for idx, row in _iter_atom_site_rows(chain_cif_path):
        auth_col = idx.get("_atom_site.auth_asym_id")
        if auth_col is not None:
            return row[auth_col]
    return None


def _extract_ca_from_full_cif(cif_path, target_entity, keep_chain=None):
    """Wyciąga słownik {label_seq_id: (x, y, z, b_factor)} dla atomów CA wybranej encji."""
    ca_coords = {}
    first_model = None
    chosen_chain = keep_chain

    for idx, row in _iter_atom_site_rows(cif_path):
        if row[idx["_atom_site.label_entity_id"]] != target_entity:
            continue

        model_col = idx.get("_atom_site.pdbx_PDB_model_num")
        if model_col is not None:
            mdl = row[model_col]
            if first_model is None:
                first_model = mdl
            elif mdl != first_model:
                continue

        chain_id = row[idx["_atom_site.auth_asym_id"]]
        if chosen_chain is None:
            chosen_chain = chain_id
        elif chain_id != chosen_chain:
            continue

        if row[idx["_atom_site.label_atom_id"]] != "CA":
            continue

        # Jeśli reszta ma kilka konformacji alternatywnych (altloc, np. A/B lub B/C),
        # warunek `pos not in ca_coords` poniżej zachowuje pierwszą napotkaną konformację.
        lseq = row[idx["_atom_site.label_seq_id"]]
        if not lseq.isdigit():
            continue

        pos = int(lseq)
        if pos not in ca_coords:
            x = float(row[idx["_atom_site.Cartn_x"]])
            y = float(row[idx["_atom_site.Cartn_y"]])
            z = float(row[idx["_atom_site.Cartn_z"]])
            b_col = idx.get("_atom_site.B_iso_or_equiv")
            b_val = float(row[b_col]) if b_col is not None and row[b_col] not in (".", "?") else 0.0
            ca_coords[pos] = (x, y, z, b_val)

    return ca_coords


def _align_chain_to_fasta(chain_residues, fasta_seq):
    """Awaryjne dopasowanie Needlemana-Wunscha, gdy dostępny jest tylko plik chains/<split>/<ID>.cif."""
    m, n = len(chain_residues), len(fasta_seq)
    # Proste programowanie dynamiczne bez kar za przerwy w strukturze krystalicznej (missing residues)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    bt = [[0] * (n + 1) for _ in range(m + 1)]  # 1: diag, 2: skip fasta (gap w krysztale), 3: skip chain

    for i in range(1, m + 1):
        c_aa = chain_residues[i - 1][0]
        for j in range(1, n + 1):
            f_aa = fasta_seq[j - 1]
            score_match = 3 if c_aa == f_aa else (1 if "X" in (c_aa, f_aa) else -3)
            diag = dp[i - 1][j - 1] + score_match
            skip_f = dp[i][j - 1]       # brakująca reszta w krysztale
            skip_c = dp[i - 1][j] - 4
            if diag >= skip_f and diag >= skip_c:
                dp[i][j], bt[i][j] = diag, 1
            elif skip_f >= skip_c:
                dp[i][j], bt[i][j] = skip_f, 2
            else:
                dp[i][j], bt[i][j] = skip_c, 3

    ca_coords = {}
    i, j = m, n
    while i > 0 and j > 0:
        move = bt[i][j]
        if move == 1:
            _, x, y, z, b_val = chain_residues[i - 1]
            ca_coords[j] = (x, y, z, b_val)
            i -= 1
            j -= 1
        elif move == 2:
            j -= 1
        else:
            i -= 1
    return ca_coords


def _extract_ca_from_chain_only(chain_cif_path, fasta_seq):
    """Tryb awaryjny dla wyciętego pliku łańcucha bez pełnego pliku structures/<split>/pdb/."""
    residues = []
    seen = set()
    first_model = None
    for idx, row in _iter_atom_site_rows(chain_cif_path):
        if row[idx["_atom_site.group_PDB"]] != "ATOM":
            continue
        model_col = idx.get("_atom_site.pdbx_PDB_model_num")
        if model_col is not None:
            mdl = row[model_col]
            if first_model is None:
                first_model = mdl
            elif mdl != first_model:
                continue
        if row[idx["_atom_site.label_atom_id"]] != "CA":
            continue
        ins_col = idx.get("_atom_site.pdbx_PDB_ins_code")
        ins = row[ins_col] if ins_col is not None else "?"
        key = (row[idx["_atom_site.auth_seq_id"]], ins)
        if key in seen:
            continue
        seen.add(key)
        comp = row[idx["_atom_site.label_comp_id"]]
        aa1 = AA3_TO_1.get(comp, "X")
        x = float(row[idx["_atom_site.Cartn_x"]])
        y = float(row[idx["_atom_site.Cartn_y"]])
        z = float(row[idx["_atom_site.Cartn_z"]])
        b_col = idx.get("_atom_site.B_iso_or_equiv")
        b_val = float(row[b_col]) if b_col is not None and row[b_col] not in (".", "?") else 0.0
        residues.append((aa1, x, y, z, b_val))

    return _align_chain_to_fasta(residues, fasta_seq)


def write_reference_pdb(path, fasta_sequence, ca_coords):
    """Zapisuje ustandaryzowany plik PDB ze współrzędnymi CA i kanoniczną numeracją (1..N)."""
    positions = sorted(pos for pos in ca_coords if 1 <= pos <= len(fasta_sequence))
    if not positions:
        raise ValueError(f"Brak dopasowanych atomów CA dla: {path.stem}")

    tmp_path = path.with_suffix(".pdb.part")
    with tmp_path.open("w", encoding="ascii") as out:
        for atom_idx, pos in enumerate(positions, start=1):
            aa = fasta_sequence[pos - 1]
            resname = AA3.get(aa, "UNK")
            x, y, z, b_val = ca_coords[pos]
            b_clamped = max(-99.99, min(999.99, b_val))
            out.write(
                f"ATOM  {atom_idx:5d}  CA  {resname:3s} A{pos:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}"
                f"{1.0:6.2f}{b_clamped:6.2f}          "
                f"{'C':>2s}  \n"
            )
        last_pos = positions[-1]
        last_resname = AA3.get(fasta_sequence[last_pos - 1], "UNK")
        out.write(f"TER   {len(positions) + 1:5d}      {last_resname:3s} A{last_pos:4d}\n")
        out.write("END\n")
    tmp_path.replace(path)
    return len(positions)


def prepare_single_reference(protein_id, fasta_sequence, split, structures_root, chains_root, out_dir, overwrite=False):
    """Przygotowuje pojedynczą strukturę referencyjną PDB dla zadanego białka."""
    out_path = out_dir / f"{protein_id}.pdb"
    if out_path.exists() and not overwrite:
        return out_path

    af_match = AF_RE.match(protein_id)
    if af_match:
        acc, frag = af_match.group(1), af_match.group(2)
        cif_path = structures_root / split / "af" / f"AF-{acc}-{frag}-model_{AF_VERSION}.cif"
        if not cif_path.exists():
            raise FileNotFoundError(f"Brak pliku referencyjnego AFDB: {cif_path}")
        ca_coords = _extract_ca_from_full_cif(cif_path, target_entity="1")
    else:
        entry, entity = protein_id.rsplit("_", 1)
        full_cif = structures_root / split / "pdb" / f"{entry}.cif"
        chain_cif = chains_root / split / f"{protein_id}.cif"

        if full_cif.exists():
            keep_chain = _detect_selected_chain(chain_cif)
            ca_coords = _extract_ca_from_full_cif(full_cif, target_entity=entity, keep_chain=keep_chain)
        elif chain_cif.exists():
            ca_coords = _extract_ca_from_chain_only(chain_cif, fasta_sequence)
        else:
            raise FileNotFoundError(
                f"Brak pliku struktury PDB dla {protein_id}: sprawdzono {full_cif} oraz {chain_cif}"
            )

    write_reference_pdb(out_path, fasta_sequence, ca_coords)
    return out_path


def prepare_references(
    split=SPLIT,
    fasta_file=None,
    data_dir=DATA_DIR,
    output_dir=None,
    limit=None,
    workers=WORKERS,
    overwrite=False,
):
    """Przygotowuje struktury referencyjne PDB/AFDB dla całego splitu (lub pierwszych N białek)."""
    fasta_path = Path(fasta_file) if fasta_file is not None else FASTA_DIR / f"{split}.fasta"
    out_dir = Path(output_dir) if output_dir is not None else OUTPUT_ROOT / split
    out_dir.mkdir(parents=True, exist_ok=True)

    structures_root, chains_root = _resolve_storage_roots(data_dir)
    records = read_fasta(fasta_path)
    if limit is not None:
        records = records[:limit]

    print(f"Przygotowuję struktury referencyjne ({split}): {len(records)} białek -> {out_dir}")

    def _job(item):
        pid, seq = item
        return prepare_single_reference(
            protein_id=pid,
            fasta_sequence=seq,
            split=split,
            structures_root=structures_root,
            chains_root=chains_root,
            out_dir=out_dir,
            overwrite=overwrite,
        )

    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        prepared_paths = list(pool.map(_job, records))

    print(f"Gotowe struktury referencyjne ({split}): {len(prepared_paths)} plików w {out_dir.resolve()}")
    return out_dir


def _parse_limit(value):
    if value is None or str(value).lower() in ("none", "all"):
        return None
    return int(value)


def main():
    parser = argparse.ArgumentParser(
        description="Przygotowuje ustandaryzowane struktury referencyjne (PDB i AFDB) do ewaluacji."
    )
    parser.add_argument("--split", choices=("test", "eval", "train"), default=SPLIT, help="Wybór zbioru.")
    parser.add_argument("--fasta", type=Path, default=None, help="Opcjonalna ścieżka do pliku FASTA.")
    parser.add_argument("--data-dir", type=Path, default=DATA_DIR, help="Katalog ze strukturami (domyślnie data/).")
    parser.add_argument("--output-dir", type=Path, default=None, help="Katalog wyjściowy na referencyjne pliki PDB.")
    parser.add_argument("--limit", type=_parse_limit, default=None, help="Limit liczby białek (domyślnie wszystkie).")
    parser.add_argument("--workers", type=int, default=WORKERS, help="Liczba wątków roboczych.")
    parser.add_argument("--overwrite", action="store_true", help="Nadpisz istniejące pliki referencyjne.")
    args = parser.parse_args()

    prepare_references(
        split=args.split,
        fasta_file=args.fasta,
        data_dir=args.data_dir,
        output_dir=args.output_dir,
        limit=args.limit,
        workers=args.workers,
        overwrite=args.overwrite,
    )


if __name__ == "__main__":
    main()
