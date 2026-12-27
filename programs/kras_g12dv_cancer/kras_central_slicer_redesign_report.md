# Rediseño `KRAS` G12D / G12V — siRNA en Sitio Catalítico Central (`Ago2` pos. 10–11) con Mismatch Secundario Intencional

> **Cribado real GRCh38 (`465,769` transcritos, `synthetic_pilot=False`):** `76` diseños centrales (`5'-U` + pos. 10–11) cribados → **`41` con `0` off-targets `<=2mm`** y **`27` con asimetría RISC favorable**. Sin colisiones `HRAS`/`NRAS`/`KRASP1` (`<=2mm`). **0 `pass` incondicionales.**

| Lead ID | Alelo | Pos. SNP | Mismatch 2.º | Guía 5'→3' | OT GRCh38 `<=2mm` | `B3` Huesken | $\Delta\Delta G$ (WT−Mut) | Asim. RISC |
|---|---|---:|---|---|---:|---:|---:|---:|
| `KRAS-G12D-P10-5U-MM13C` | `G12D` | `10` | pos.13→`C` | `UCUACGCCAUCACCUCCAACU` | **`0`** | `0.6614` | `+0.56` | `+1.36` |
| `KRAS-G12D-P10-5U-MM14A` | `G12D` | `10` | pos.14→`A` | `UCUACGCCAUCAGAUCCAACU` | **`0`** | `0.6058` | `+0.56` | `+1.36` |
| `KRAS-G12D-P11-5U-MM15A` | `G12D` | `11` | pos.15→`A` | `UCCUACGCCAUCAGAUCCAAC` | **`0`** | `0.5985` | `+0.56` | `+2.68` |
| `KRAS-G12V-P10-5U` | `G12V` | `10` | Solo `5'-U` (pos. 1) | `UCUACGCCAACAGCUCCAACU` | **`0`** | `0.5627` | `+4.93` | `+1.36` |
| `KRAS-G12V-P11-5U` | `G12V` | `11` | Solo `5'-U` (pos. 1) | `UCCUACGCCAACAGCUCCAAC` | **`0`** | `0.5625` | `+4.93` | `+2.68` |
| `KRAS-G12V-P10-5U-MM13A` | `G12V` | `10` | pos.13→`A` | `UCUACGCCAACAACUCCAACU` | **`0`** | `0.7` | `+4.93` | `+1.36` |
