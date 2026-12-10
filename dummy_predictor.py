import argparse
from pathlib import Path
try:
    import skbio
except ImportError:
    skbio = None
import torch
from torch import nn
from torch.nn import functional as F

FASTA_FILE = Path("fasta/test.fasta")
OUTPUT_DIR = Path("dummy_test")

BATCH_SIZE = 16
MAX_LENGTH = 1024
LIMIT = 5               # None = wszystkie białka
SEED = 42


# Słownik: 20 aminokwasów + X + PAD
STANDARD = "ACDEFGHIKLMNPQRSTVWY"
VOCAB = list(STANDARD) + ["X", "PAD"]
AA_TO_INDEX = {aa: i for i, aa in enumerate(VOCAB)}

# Nazwy aminokwasów używane w pliku PDB
AA3 = dict(zip(STANDARD, (
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN "
    "PRO GLN ARG SER THR VAL TRP TYR"
).split()))
AA3["X"] = "UNK"


def _iter_fasta_fallback(path):
    """Prosty parser FASTA używany, gdy pakiet scikit-bio nie jest zainstalowany."""
    protein_id = None
    chunks = []
    with Path(path).open("r", encoding="utf-8-sig") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if protein_id is not None:
                    yield protein_id, "".join(chunks)
                protein_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if protein_id is not None:
            yield protein_id, "".join(chunks)


def read_fasta(path):
    """Wczytuje ID i sekwencje białek."""
    records = []

    if skbio is not None:
        raw_records = (
            (record.metadata["id"], str(record).upper())
            for record in skbio.io.read(str(path), format="fasta")
        )
    else:
        raw_records = (
            (protein_id, seq.upper())
            for protein_id, seq in _iter_fasta_fallback(path)
        )

    for protein_id, sequence in raw_records:
        if not sequence:
            raise ValueError(f"Pusta sekwencja: {protein_id}")

        # Niestandardowe aminokwasy zamieniamy na X.
        sequence = "".join(
            aa if aa in STANDARD else "X"
            for aa in sequence
        )

        records.append((protein_id, sequence))

    if not records:
        raise ValueError("Plik FASTA jest pusty.")

    return records


def encode_batch(sequences, max_length=MAX_LENGTH):
    """Zamiana sekwencji na wejście modelu: Tworzy wejście (B, D, 22) oraz maskę (B, D)."""
    # Początkowo wszystkie pozycje to PAD.
    tokens = torch.full(            #tablcia do wypełnienia o wymairach liczba białek x MAX_LENGTH
        (len(sequences), max_length),
        AA_TO_INDEX["PAD"],
        dtype=torch.long
    )

    for row, sequence in enumerate(sequences):
        sequence = sequence[:max_length]
        indices = [AA_TO_INDEX[aa] for aa in sequence]

        tokens[row, :len(indices)] = torch.tensor(indices)

    # True = aminokwas, False = dopełnienie.
    mask = tokens != AA_TO_INDEX["PAD"]

    encoded = F.one_hot(tokens, num_classes=len(VOCAB)).float()

    return encoded, mask


class DummyPredictor(nn.Module):
    """Generuje losowe współrzędne zamiast prawdziwej predykcji."""

    def forward(self, encoded, mask):
        batch_size, max_length, vocabulary_size = encoded.shape

        coordinates = torch.randn(
            batch_size, max_length, 3,
            device=encoded.device
        ) * 10.0

        # Każde białko otrzymuje macierz (L, 3), bez paddingu.
        predictions = []

        for i in range(batch_size):
            predictions.append(coordinates[i][mask[i]])

        return predictions


def write_pdb(path, sequence, coordinates):
    """Zapisuje jeden atom CA na każdy aminokwas."""
    coordinates = coordinates.detach().cpu().tolist()

    if len(sequence) != len(coordinates):
        raise ValueError("Liczba aminokwasów i współrzędnych jest różna.")

    with path.open("w", encoding="ascii") as output:
        #output.write("REMARK 900 DUMMY RANDOM COORDINATES\n")

        for i, (aa, xyz) in enumerate(zip(sequence, coordinates), start=1):
            x, y, z = xyz

            #odstępy bo PDB ma ustalone kolumny
            line = (
                f"ATOM  {i:5d}  CA  {AA3[aa]:3s} A{i:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}"
                f"{1.0:6.2f}{0.0:6.2f}          "
                f"{'C':>2s}  \n"
            )
            output.write(line)

        output.write(
            f"TER   {len(sequence) + 1:5d}      "
            f"{AA3[sequence[-1]]:3s} A{len(sequence):4d}\n"
        )
        output.write("END\n")


def generate_predictions(
    fasta_file=FASTA_FILE,
    output_dir=OUTPUT_DIR,
    batch_size=BATCH_SIZE,
    max_length=MAX_LENGTH,
    limit=LIMIT,
    seed=SEED,
    overwrite=False,
):
    """Generuje pliki PDB z predykcjami dla wybranego pliku FASTA."""
    fasta_file = Path(fasta_file)
    output_dir = Path(output_dir)

    if not 1 <= max_length <= 9999 or batch_size < 1:
        raise ValueError("MAX_LENGTH: 1–9999, BATCH_SIZE: co najmniej 1.")

    if limit is not None and limit < 1:
        raise ValueError("LIMIT musi być dodatni albo równy None.")

    torch.manual_seed(seed)

    records = read_fasta(fasta_file)

    if limit is not None:
        records = records[:limit]

    #nowy folder dla każdego uruchomienia (chyba że jawnie podano overwrite=True)
    output_dir.mkdir(parents=True, exist_ok=overwrite)

    model = DummyPredictor().eval()

    truncated = sum(len(sequence) > max_length for _, sequence in records)
    print(f"Białka: {len(records)}, do obcięcia: {truncated}")

    with torch.inference_mode():        #wyłączamy obliczanie gradientów, bo nie potrzebujemy ich do predykcji
        for start in range(0, len(records), batch_size):
            batch = records[start:start + batch_size]
            sequences = [sequence for _, sequence in batch]

            encoded, mask = encode_batch(sequences, max_length=max_length)
            predictions = model(encoded, mask)

            for number, ((protein_id, sequence), coordinates) in enumerate(
                zip(batch, predictions), start=start + 1
            ):
                sequence = sequence[:max_length]        #obcięcie do zapisu

                #nazwa pliku
                safe_id = "".join(
                    character if character.isalnum() else "_"
                    for character in protein_id
                )[:80]

                path = output_dir / f"{number:05d}_{safe_id}.pdb"
                write_pdb(path, sequence, coordinates)

            print(f"Zapisano {start + len(batch)}/{len(records)}")

    print(f"Gotowe: {output_dir.resolve()}")
    return output_dir


def _parse_limit(value):
    if value is None or str(value).lower() in ("none", "all"):
        return None
    return int(value)


def main():
    parser = argparse.ArgumentParser(
        description="Generuje przewidywane struktury C-alpha (dummy predictor) z pliku FASTA."
    )
    parser.add_argument("--fasta", type=Path, default=FASTA_FILE, help="Ścieżka do pliku FASTA.")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR, help="Folder docelowy na pliki PDB.")
    parser.add_argument("--batch-size", type=int, default=BATCH_SIZE, help="Rozmiar batcha.")
    parser.add_argument("--max-length", type=int, default=MAX_LENGTH, help="Maksymalna długość sekwencji.")
    parser.add_argument(
        "--limit",
        type=_parse_limit,
        default=LIMIT,
        help="Liczba białek do przetworzenia lub 'all'/'None' dla wszystkich.",
    )
    parser.add_argument("--seed", type=int, default=SEED, help="Ziarno losowości PyTorch.")
    parser.add_argument("--overwrite", action="store_true", help="Zezwól na zapis do istniejącego folderu.")
    args = parser.parse_args()

    generate_predictions(
        fasta_file=args.fasta,
        output_dir=args.output_dir,
        batch_size=args.batch_size,
        max_length=args.max_length,
        limit=args.limit,
        seed=args.seed,
        overwrite=args.overwrite,
    )


if __name__ == "__main__":
    main()
