# ICS 691G Project: Benchmarking Viterbi Decoding for CpG Island Detection

This repository contains all the code for this project. 
This project contains multiple implementations of Viterbi's algorithm. 
For more information, read the paper, located in the `Report/` directory,
titled `hvt_final.pdf`. We investigate three different floating-point types
calculation types, and storage strategies. 

Experiments were run using both synthetic and empirical Hidden Markov Models and 
genomic sequences. Empirical experiments were performed using chromosome 12 and 20 
of the human reference genome. 

## Requirements:
- CMake 4.2.3 or newer
- C++17-compatible compiler (this project uses g++)
- GNU Time `usr/bin/time` (for peak memory benchmarking, was done on Ubuntu)
- Python with NumPy, pandas, Matplotlib and Jupyter notebooks for data preparation and analysis

## Build from source
Run all commands from the root directory unless otherwise specified.

Building uses `cmake` and is as follows:

```bash
mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
```
Benchmakrs use Release mode (`-O3 -DNDEBUG` with GCC), no `ffast-math`.
## Implementation and Usage

```
cd build
./cpg_viterbi <path_to_sequence> <data_type> <algorithm> <mode>
                    [empirical_count_file_path] [chromosome output_filepath]
```

The executable is called `cpg_viterbi`, and invoking it from the command-line
without any argument will display usage information. The table with the argument options is shown below. 

| Argument | Options                                                     |
|---|-------------------------------------------------------------|
| `path_to_sequence` | Plain-text nucleotide sequence                              |
| `data_type` | `float`, `double`, `long_double`                            |
| `algorithm` | `probability`, `log`, `scaled` (JIT scaling)                |
| `mode` | `full`, `rolling`, `checkpoint`                             |
| `empirical_count_file_path` | Optional: uses the synthetic HMM if not provided            |
| `chromosome output_filepath` | Optional: path to exporting predictions to BED for analysis |

Note that the `<path_to_sequence>` argument will only take a `.txt` file, and the input sequence
must be provided as a single line of uppercase nucleotides. BED coordinates are zero-based and half-open [start, end). 

Examples: 
```
./build/cpg_viterbi data/toy_sequence.txt double probability full
./build/cpg_viterbi data/toy_sequence.txt double log rolling
./build/cpg_viterbi data/toy_sequence.txt double scaled checkpoint

# Export predicted islands
./build/cpg_viterbi data/toy_sequence.txt double log checkpoint \
    chrToy data/toy_predictions.bed
```

If you have a FASTA file you would 
like to convert, use `scripts/preprocess_fasta.py` with the path to your FASTA file as an argument. 
More specifically: `python3 preprocess_fasta.py <path_to_input_fasta> <path_to_output_txt>`

## Preparing Data
### Synthetic Sequences
Running the script below will generate sequences of length 1,000, 10,000, 100,000, 1,000,000, and 10,000,000 base pairs using 
random state 691. Create a Python environment if you have not already, and install dependencies: 
```
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy pandas matplotlib jupyter
python3 scripts/generate_synthetic_sequences.py
```

### Empirical Sequences and HMM
Chromosome 12 is used for training an empirical HMM, and chromosome 20 is used for testing. Download the data using the command below. 
```
mkdir -p data/empirical
(
    cd data/empirical
    wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr12.fa.gz
    wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz
    wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz
)
python3 scripts/preprocess_fasta.py data/empirical/chr20.fa.gz data/empirical/chr20.txt
```
To regenerate empirical HMM counts, set up a Python environment (if you have not already) and navigate to the scripts directory to run Jupyter notebook: 
``` 
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy pandas matplotlib jupyter
(cd scripts && jupyter notebook measure_hmm_params.ipynb)
```
Run the `measure_hmm_params.ipynb` notebook to train the empirical HMM. It reads the FASTA and creates the count file. 

## Benchmarking
Execution time is measured internally using the C++ `chrono` library with `steady_clock` and is reported in milliseconds.
Peak memory usage is measured using GNU time. The peak memory is reported as the `Maximum Resident Set Set Size (kbytes)` in the terminal output. 
To reproduce all benchmarks performed for this project, 
use the following bash command from the root directory: 
```
set -euo pipefail

out="experiments"
mkdir -p "$out/logs" "$out/predictions"

run() {
    local id="$1"
    shift
    /usr/bin/time -v ./build/cpg_viterbi "$@" 2>&1 |
        tee "$out/logs/$id.log"
}

# Synthetic numerical stability and accuracy
i=1
for algorithm in probability log scaled; do
    for type in float double long_double; do
        id=$(printf 'N%03d' "$i")
        run "$id" experiments/inputs/synthetic_100000.txt \
            "$type" "$algorithm" checkpoint \
            chrSynthetic "$out/predictions/$id.bed"
        i=$((i + 1))
    done
done

# Synthetic runtime and memory
i=1
for type in double float long_double; do
    for n in 1000 10000 100000 1000000 10000000; do
        for mode in full rolling checkpoint; do
            id=$(printf 'P%03d' "$i")
            run "$id" "experiments/inputs/synthetic_$n.txt" \
                "$type" log "$mode"
            i=$((i + 1))
        done
    done
done

# Empirical benchmarks
i=1
for mode in checkpoint full rolling; do
    for algorithm in log scaled; do
        for type in float double long_double; do
            id=$(printf 'E%03d' "$i")
            run "$id" data/empirical/chr20.txt \
                "$type" "$algorithm" "$mode" \
                data/empirical/chr12_hmm_counts.txt \
                chr20 "$out/predictions/$id.bed"
            i=$((i + 1))
        done
    done
done
```
Decoding status is present in each log file. 
## Analysis
Run the notebooks in order in the `scripts/` directory:
- `compare_empirical_predictions.ipynb`: compares BED predictions against E003 (long double, log, checkpoint). N006 is the corresponding synthetic reference
- `evaluate_predictions.ipynb`: compare chromosome 20 predictions with UCSC annotations. Use the E002 BED file (double, log, checkpoint) as the prediction input, or generate the expected file with the command below. If the python notebook throws an error, it is likely due to the file not being present. If that is the case, definitely run the command below. 
```
./build/cpg_viterbi data/empirical/chr20.txt double log checkpoint \
    data/empirical/chr12_hmm_counts.txt \
    chr20 data/empirical/chr20_predictions_log_double_checkpoint.bed
```
- `plot_results_presentation.ipynb`: generate plots from the experiment data CSVs in data/experimental/
- Note: `data_processing.ipynb` in the root directory is an old notebook for the midpoint report. It is no longer used for the final report figure generation.

Note: for the third notebook above, the results from the benchmark logs were manually aggregated into Google Sheets and exported as CSV files. 
The original experimental results are included in `data/experimental/`. To reproduce the figures presented in the report, run all cells in `scripts/plot_results_presentation.ipynb`.
