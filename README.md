# Protein Structure Prediction

Projekt na przedmiot **Machine Learning in Bioinformatics**. Repozytorium zawiera przygotowany podział białek na zbiory danych, sekwencje FASTA i szablon predyktora struktury.

**Obecny model jest modelem dummy:** generuje losowe współrzędne, nie jest trenowany i nie przewiduje biologicznie poprawnych struktur. Sprawdzamy przepływ danych od sekwencji do pliku PDB.

## Szybki start — uruchomienie predyktora

Jeśli folder `fasta/` zawiera gotowe sekwencje, nie trzeba ponownie tworzyć splitów ani pobierać struktur.

### 1. Przygotuj środowisko

W Anaconda Prompt / Miniconda Prompt:

```bash
conda create -n psp -c conda-forge python=3.11 scikit-bio pip -y
conda activate psp
python -m pip install torch --index-url https://download.pytorch.org/whl/cpu
```

CPU wystarczy do uruchomienia dummy predictora. Przy kolejnych uruchomieniach wystarczy `conda activate psp`.

### 2. Wybierz dane w kodzie

W uproszczonej wersji `dummy_predictor.py` ustawienia znajdują się na początku pliku:

```python
FASTA_FILE = Path("fasta/test.fasta")
OUTPUT_DIR = Path("dummy_test_proba")
BATCH_SIZE = 16
MAX_LENGTH = 1024
LIMIT = 5               # None = wszystkie białka z wybranego FASTA
SEED = 42
```

### 3. Uruchom program

Z głównego folderu repozytorium:

```bash
python dummy_predictor.py
```

W folderze `dummy_test_proba/` powstanie po jednym pliku `.pdb` na białko. Folder wynikowy musi być nowy; przy kolejnej próbie zmień `OUTPUT_DIR`.

Aby przetworzyć inny split, zmień `FASTA_FILE` i folder wynikowy. Nie trzeba uruchamiać wszystkich splitów do sprawdzenia szablonu — nie odbywa się tu trening.

## Co znajduje się w repozytorium?

| Plik / folder | Rola |
| --- | --- |
| `fasta/` | Sekwencje w plikach `train.fasta`, `eval.fasta`, `test.fasta`. |
| `clusters-by-entity-50.txt` | Klastry RCSB używane do oddzielania splitów. Jeden wiersz odpowiada jednemu klastrowi. |
| `clusters-by-entity-100.txt` | Dodatkowe grupowanie używane do ograniczania redundancji podczas wyboru rekordów. |
| `prepare_splits.py` | Tworzenie splitów, opcjonalne pobieranie struktur i wycinanie łańcuchów PDB. |
| `train_ids_mixed.txt` | Lista 4000 ID w zbiorze treningowym. |
| `eval_ids_mixed.txt` | Lista 500 ID w zbiorze walidacyjnym. |
| `test_ids_mixed.txt` | Lista 500 ID w zbiorze testowym. |
| `split_metadata_mixed.json` | Parametry podziału, informacje o plikach klastrów i składzie zbiorów. |
| `prepare_fasta.py` | Tworzy pliki FASTA na podstawie istniejących list ID. |
| `dummy_predictor.py` | Wczytuje FASTA, koduje sekwencje i zapisuje losowe współrzędne Cα do PDB. |
| `prepare_splits.log` | Zapis komunikatów z wcześniejszego uruchomienia; nie jest wejściem predyktora. |
| `.gitignore` | Reguły wykluczania lokalnych plików, m.in. struktur i łańcuchów. |

Duże foldery `structures/` i `chains/` zostały usunięte z repozytorium. Można je odtworzyć lokalnie; nie są potrzebne do uruchomienia dummy predictora.

## Jak przygotowaliśmy dane?

### 1. Podział na train / eval / test

Korzystamy z klastrów sekwencji RCSB. Z wybranych klastrów 50% wybieramy po 10 rekordów, a każdy wykorzystany klaster przypisujemy tylko do jednego splitu. Zapobiega to rozdzieleniu członków tego samego klastra między trening i test.

| Split | Liczba białek | Źródła |
| --- | ---: | --- |
| Train | 4000 | PDB + AFDB |
| Eval | 500 | PDB + AFDB |
| Test | 500 | Tylko PDB |

Rekordy MA są wykluczane. Klastry 100% dodatkowo ograniczają wybór podobnych lub powtarzających się rekordów. Ten filtr nie jest gwarancją pełnej unikalności sekwencji. W wykonanej kontroli 5000 rekordów zawierało 4984 unikalne sekwencje i 7 grup duplikatów, ale nie stwierdzono identycznych sekwencji współdzielonych między splitami.

Podział według klastrów 50% nie oznacza, że wszystkie pary białek z różnych splitów mają podobieństwo poniżej 50% ani że nie są ewolucyjnie powiązane.

**Do pracy używamy zapisanych list ID.** Odtworzenie tego samego podziału wymaga tego samego kodu, ustawień i plików klastrów — sam seed nie wystarczy, jeśli zmienią się dane wejściowe.

### 2. Pobieranie struktur i wycinanie łańcuchów

ID pozwala zbudować adres gotowej struktury na serwerze. Dla PDB pobierany jest cały wpis `.cif`, a następnie wybierany łańcuch odpowiadający wskazanej encji. Dla AFDB pobierany jest model wskazany przez przekształcone ID.

Przykład: `4HHB_1` oznacza wpis `4HHB` i encję `1`. Cały wpis pobieramy do `structures/<split>/pdb/`, a wybrany łańcuch zapisujemy do `chains/<split>/`. Modele AF trafiają do `structures/<split>/af/` i są pomijane przez funkcję wycinania łańcuchów PDB.

Opcjonalna instalacja do ekstrakcji:

```bash
python -m pip install biopython
```

Dostępne wywołania:

```bash
python prepare_splits.py
python prepare_splits.py --download
python prepare_splits.py --chains
python prepare_splits.py --download --chains
```

To **alternatywne warianty**, nie lista komend do wykonania po kolei:

- bez flag: utworzenie i zapis splitów;
- `--download`: dodatkowo pobranie struktur;
- `--chains`: dodatkowo wycięcie łańcuchów z istniejących struktur;
- obie flagi: pobranie struktur i wycięcie łańcuchów.

**Uwaga:** w omawianej wersji każdy z tych wariantów najpierw uruchamia `make_splits()` i nadpisuje listy ID. Nie uruchamiaj go tylko po to, żeby skorzystać z gotowych FASTA. Jeśli listy zostały zmienione, ekstrakcję trzeba uruchomić z istniejących list zamiast ponownie generować podział. Zachowaj oba oryginalne pliki klastrów — kod może ponownie je pobrać, jeśli jednego brakuje.

### 3. Przygotowanie FASTA

`prepare_fasta.py` wczytuje listy `*_ids_mixed.txt`, odczytuje sekwencje z cache lub pobiera brakujące z metadanych encji RCSB. Zapisuje je do osobnych plików zgodnie z istniejącym podziałem. Nie losuje nowych splitów i nie porównuje sekwencji pod kątem duplikatów.

Ustawienia uproszczonej wersji:

```python
INPUT_DIR = Path(".")
CACHE_DIR = Path("sequence_check/cache")
OUTPUT_DIR = Path("fasta")
WORKERS = 4
```

Uruchomienie, jeśli trzeba odtworzyć FASTA:

```bash
python prepare_fasta.py
```

Przy kompletnych danych wynik to 4000, 500 i 500 rekordów. Wcześniejszy cache przyspiesza działanie, ale nie jest wymagany. Zapis FASTA rozpoczyna się po odczytaniu wszystkich potrzebnych sekwencji; ponowne uruchomienie nadpisuje pliki wynikowe.

## Jak działa dummy predictor?

1. `read_fasta()` wczytuje ID i sekwencje przez `skbio.io.read()`; niestandardowe symbole są mapowane na `X`.
2. `encode_batch()` zamienia symbole na indeksy, dopełnia krótkie sekwencje przez `PAD` i obcina długie do `MAX_LENGTH`.
3. Powstają wektory one-hot oraz maska wskazująca prawdziwe reszty.
4. Model PyTorch losuje współrzędne `(x, y, z)` i usuwa pozycje paddingu z wyniku.
5. `write_pdb()` zapisuje dokładnie jeden rekord `ATOM` Cα na każdą przetworzoną resztę aminokwasową.

| Element | Format |
| --- | --- |
| Wejście modelu | `(B, D, 22)` — liczba białek, maksymalna długość, rozmiar słownika |
| Słownik | 20 standardowych aminokwasów + `X` + `PAD` |
| Maska | `(B, D)`; `True` dla aminokwasów, `False` dla paddingu |
| Wyjście dla jednego białka | `(L, 3)`, gdzie `L = min(długość sekwencji, D)` |
| Wynik na dysku | Osobny plik PDB dla każdego białka |

`X` jest rzeczywistą pozycją sekwencji i otrzymuje współrzędne. `PAD` jest sztucznym dopełnieniem i nie trafia do pliku PDB. Occupancy i B-factor są stałymi wartościami technicznymi (`1.00` i `0.00`), a nie oceną pewności modelu.

## Dlaczego MAX_LENGTH = 1024?

To aktualne ustawienie demonstracyjne, nie parametr wybrany na podstawie jakości predykcji. Analiza naszych 5000 sekwencji dała następujące wyniki:

| Limit | Obcięte białka | % białek | % utraconych aminokwasów w całym zbiorze |
| ---: | ---: | ---: | ---: |
| 512 | 1022 | 20,44% | 16,29% |
| 768 | 409 | 8,18% | 7,45% |
| 1024 | 185 | 3,70% | 3,73% |
| 1536 | 41 | 0,82% | 1,14% |
| 2048 | 24 | 0,48% | 0,27% |
| 2560 | 0 | 0,00% | 0,00% |

Najdłuższa sekwencja ma 2503 aminokwasy. Dla limitu 1024 obcięcie obejmuje 119 białek train, 35 eval i 31 test. W teście tracimy przy tym 10,81% aminokwasów, więc wynik łączny nie oddaje w pełni wpływu na każdy split.

## Podgląd wyników i dalsza praca

PDB można otworzyć tekstowo lub w PyMOL. Chaotyczny kształt jest oczekiwany: model nie zachowuje geometrii białka i losuje pozycje niezależnie.

Do dummy predictora wystarczy FASTA. Prawdziwe struktury `.cif` będą potrzebne jako cele treningowe przy tworzeniu właściwego modelu. Trzeba będzie dopasować reszty z sekwencji do współrzędnych Cα oraz zamaskować brakujące współrzędne. Ta maska dostępności struktury jest czymś innym niż maska paddingu.

## Najczęstsze problemy

- **Nie znaleziono FASTA:** uruchom skrypt z głównego folderu repozytorium i sprawdź `FASTA_FILE`.
- **Folder wynikowy już istnieje:** ustaw nową nazwę `OUTPUT_DIR`.
- **Brak biblioteki:** sprawdź, czy aktywne jest środowisko `psp`. Instaluj pakiety przez `python -m pip`.
- **Problemy z instalacją na Pythonie 3.8:** użyj osobnego środowiska Python 3.11 opisanego wyżej.
- **Brak structures/ lub chains/ po sklonowaniu:** foldery nie są przechowywane w repozytorium; dummy predictor ich nie potrzebuje.

Opis wywołań `dummy_predictor.py` i `prepare_fasta.py` dotyczy uproszczonych wersji z ustawieniami na początku pliku.
