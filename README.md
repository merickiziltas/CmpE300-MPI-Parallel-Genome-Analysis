# 🧬 CmpE 300 - MPI Parallel Genome Analysis

![Python](https://img.shields.io/badge/Language-Python_3-3776AB?style=for-the-badge&logo=python&logoColor=white)
![Course](https://img.shields.io/badge/Course-CmpE_300-blue?style=for-the-badge)
![Project](https://img.shields.io/badge/Project-02-e87722?style=for-the-badge)
![Topic](https://img.shields.io/badge/Topic-MPI-008675?style=for-the-badge)

---

## 📌 Executive Summary

This project compares three MPI communication patterns on the same string-matching task. Each run processes 120 input strings and reports two statistics for each of eight motifs. The [reference output](data/expected-output.txt) is identical across all three patterns.

Developed for **CmpE 300 (Analysis of Algorithms)** at **Boğaziçi University**.

[Project specification](docs/Project-Specification.pdf) · [Technical report](docs/Report.pdf)

---

## 🛠️ MPI Communication Patterns

| Pattern | Processes | Scheduling |
| --- | --- | --- |
| 1 · Dynamic task pool | At least 3 | Rank 0 assigns the next string to the first available worker. |
| 2 · Single pipeline | 4 | Three workers handle preprocessing, matching and aggregation in order. |
| 3 · Parallel pipelines | 7, 10, 13, … | Rank 0 distributes work across groups of three workers and merges their partial totals. |

```text
                      ┌─ clean → match → aggregate ─┐
Manager ── packets ───┤                             ├── Manager
                      └─ clean → match → aggregate ─┘
```

## 📊 Reading the Results

Each input row starts with an identifier. The program normalizes the remaining string, scans overlapping windows and accepts a window with at most one mismatch. Each worker produces one count per motif.

**Total Motif Frequency** sums these counts. **Sequence Prevalence** counts rows with at least one match. For example, the first motif has 642 matching windows spread across 118 rows. A row with ten matches adds ten to the first statistic and one to the second.

---

## 📂 Repository Structure

```text
CmpE300-MPI-Parallel-Genome-Analysis/
├── docs/
│   ├── Project-Specification.pdf
│   └── Report.pdf
├── src/genom_analyzer.py
├── data/
│   ├── sequences.txt
│   ├── motifs.txt
│   └── expected-output.txt
├── requirements.txt
└── README.md
```

## 🚀 How to Run

Run the commands from the repository root with Python 3.10 or later.

Install an MPI runtime with `mpiexec` on your PATH, then install the Python bindings. Each command below runs a different pattern on the same files.

```bash
python -m pip install -r requirements.txt
mpiexec -n 3 python src/genom_analyzer.py -seq data/sequences.txt -motifs data/motifs.txt -pattern 1
mpiexec -n 4 python src/genom_analyzer.py -seq data/sequences.txt -motifs data/motifs.txt -pattern 2
mpiexec -n 7 python src/genom_analyzer.py -seq data/sequences.txt -motifs data/motifs.txt -pattern 3
```

---

## 👨‍💻 Authors

This project was developed by a two-person team. **Ahmet Meriç Kızıltaş** maintains this portfolio copy. The other contributor is credited anonymously.

*Department of Computer Engineering, Boğaziçi University*
