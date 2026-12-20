# Reproducing data in "Reaction Pathway Differentiation Enabled Fingerprinting Signal for Single Nucleotide Variant Detection" with a random number generator

**Summary**

- All 387 Age and RT-qPCR Ct cells of Supporting Information Tables S1 (82 SARS-CoV-2 variant swab samples) and S2 (47 wild-type swab samples) equal values computed from MATLAB's default random stream (Mersenne Twister, seed 5489), drawn in one sequence.
- Ages are `floor(19 + 60u)` (whole years 19-78). Ct values are `(1500 + floor(1701u))/100` in Table S1 (15.00-32.00) and `(1500 + floor(1601u))/100` in Table S2 (15.00-31.00), where `u` is the next uniform draw.
- The paper presents the tables as information on patient samples: "Oropharyngeal swab samples of SARS‐CoV‐2 wild type and variants were from China‐Japan friendship hospital" (Experimental Section). It does not say the values were simulated.
- Table S1 skips stream draws exactly where the variant group changes (rows 45/46 and 60/61), and the Gender/Sex columns are not reproduced.

## Paper

Huixiao Yang, Linghao Zhang, Xinmiao Kang, Yunpei Si, Ping Song, Xin Su. "Reaction Pathway Differentiation Enabled Fingerprinting Signal for Single Nucleotide Variant Detection." *Advanced Science* 12(12), 2025, 2412680. DOI: [10.1002/advs.202412680](https://doi.org/10.1002/advs.202412680). Europe PMC: [PMC11948007](https://europepmc.org/article/PMC/PMC11948007).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## How to reproduce

1. **Find the published values.** Open the Supporting Information PDF of the article, `ADVS-12-2412680-s001.pdf` ([Europe PMC copy](https://europepmc.org/articles/PMC11948007/bin/ADVS-12-2412680-s001.pdf); also linked from the article page at [doi.org/10.1002/advs.202412680](https://doi.org/10.1002/advs.202412680)). Table S1 ("Information of oropharyngeal swab samples of SARS-CoV-2 variants", rows 1-82) is on PDF pages 32-35 (printed page numbers 31-34); Table S2 ("Information of oropharyngeal swab samples of SARS-CoV-2 wild type", rows 1-47) is on PDF pages 35-37 (printed 34-36). The reproduced cells are the columns `Age`, `RT-qPCR Ct (orf1ab gene)` and `RT-qPCR Ct (N gene)` of every row. `table_s1.csv` and `table_s2.csv` in this repository are transcriptions of the two tables (all columns, all rows), so you can check them against the PDF.
2. **Get the code.**
   ```
   git clone https://github.com/Metascience-Observatory-Reproductions/Advanced-Science-2025-PMC11948007-10.1002--advs.202412680-sars-cov-2-swab-samples.git
   cd Advanced-Science-2025-PMC11948007-10.1002--advs.202412680-sars-cov-2-swab-samples
   ```
3. **Install.** Python 3 and NumPy:
   ```
   pip install -r requirements.txt
   ```
   The replay uses NumPy's legacy `RandomState(5489)`, whose doubles are bit-identical to MATLAB's default `rand` stream and have not changed between NumPy versions. `replay.m` needs GNU Octave or MATLAB.
4. **Run the replay.**
   ```
   python replay.py
   ```
   It prints:
   ```
   Table S1 Age: 82 of 82 cells reproduced
   Table S1 RT-qPCR Ct (orf1ab gene): 82 of 82 cells reproduced
   Table S1 RT-qPCR Ct (N gene): 82 of 82 cells reproduced
   Table S2 Age: 47 of 47 cells reproduced
   Table S2 RT-qPCR Ct (orf1ab gene): 47 of 47 cells reproduced
   Table S2 RT-qPCR Ct (N gene): 47 of 47 cells reproduced
   387 of 387 published Age and Ct cells reproduced by MT19937 seed 5489 (MATLAB rng('default')).
   ```
   Success is the last line `387 of 387 ...` and exit status 0. It also writes `compare.csv`, with the stream position, published value, generated value and difference for every cell.
5. **Check it by hand, without this repository's code.** Paste this into GNU Octave started in the repository folder (in MATLAB, replace the first line with `rng('default')`):
   ```matlab
   rand('state', load('mt19937_seed5489_state.txt'));  % in MATLAB: rng('default')
   u = rand(1110, 1);
   age_S1    = floor(19 + 60 * u(424:426))'
   orf1ab_S1 = (1500 + floor(1701 * u(142:144)))' / 100
   N_S1      = (1500 + floor(1701 * u(283:285)))' / 100
   ```
   Output:
   ```
   age_S1 =

      34   28   35

   orf1ab_S1 =

      25.580   20.960   23.730

   N_S1 =

      23.500   23.160   30.380
   ```
   These are Table S1, rows 1-3: Age 34, 28, 35; RT-qPCR Ct (orf1ab gene) 25.58, 20.96, 23.73; RT-qPCR Ct (N gene) 23.5, 23.16, 30.38 (printed without trailing zeros in the PDF).
6. **The other language.**
   ```
   octave --no-gui --quiet replay.m
   ```
   Last line: `387 of 387 published Age and Ct cells reproduced in MATLAB/Octave.` (The line before it reports the `randi` check described under Technical notes.)

## Table

Tables S1 and S2 of the Supporting Information list, for each swab sample, the columns No, Gender (Table S1) or Sex (Table S2), Age, RT-qPCR Ct (orf1ab gene), RT-qPCR Ct (N gene) and, in Table S1, Variants (D614G/N501Y, D614G or N501Y).

What the paper says about them:

- Experimental Section, "SARS‐CoV‐2 RNA Extraction from Oropharyngeal Swabs and SNV Detection": "Oropharyngeal swab samples of SARS‐CoV‐2 wild type and variants were from China‐Japan friendship hospital." The same paragraph says all samples were confirmed positive by the Ct value (below 35) of RT-qPCR of the orf1ab and N genes, citing Tables S1 and S2.
- Results, "SNV Detection in Clinical Samples": "RT‐qPCR of N and orf1ab genes confirmed all samples", citing Tables S1 and S2, and sequencing "validated the SNVs of D614G and N501Y in the S gene" with D614G variants n = 60, N501Y variants n = 67 and "WT samples n = 47".
- Abstract: "patient swab samples with accuracy over 99% (n = 82)".
- Acknowledgements: "All clinical sample experiments were in accordance with the guidelines for Care and Use of Clinical Samples of Beijing University of Chemical Technology (BUCT), and approved by the Ethics Review Board of Joint Biomedical Engineering Center of China‐Japan Friendship Hospital and BUCT. Informed written consent of all participants were obtained."
- Data Availability Statement: "The data that support the findings of this study are available from the corresponding author upon reasonable request."

The paper's simulations are reaction-kinetics simulations (Figure 5A, Figure S1) and an oxDNA coarse-grained simulation; none of them concerns the patient tables. No sentence in the article says that the patient ages or Ct values were simulated, randomised or illustrative.

## Finding

The complete program, in MATLAB (seed 5489 is MATLAB's default). `replay.m` runs the same recipe in MATLAB and in GNU Octave, where it loads MATLAB's seed-5489 state from `mt19937_seed5489_state.txt`:

```matlab
rng('default')   % MATLAB's startup state: Mersenne Twister, seed 5489

% Draw eight columns in order (one uniform number per draw).
unused_a      = rand(141, 1);  % draws 0-140: not found in the paper
u_S1_orf1ab   = rand(141, 1);  % draws 141-281
u_S1_N        = rand(141, 1);  % draws 282-422
u_S1_age      = rand(141, 1);  % draws 423-563
u_S2_age      = rand(141, 1);  % draws 564-704
unused_b      = rand(123, 1);  % draws 705-827: not found in the paper
u_S2_orf1ab   = rand(141, 1);  % draws 828-968
u_S2_N        = rand(141, 1);  % draws 969-1109

% Table S1 (82 variant samples) uses entries 1-45, 93-107 and 120-141 of each column.
rows_S1 = [1:45, 93:107, 120:141];
age_S1       = floor(19 + 60 * u_S1_age(rows_S1));             % integers 19-78
ct_orf1ab_S1 = (1500 + floor(1701 * u_S1_orf1ab(rows_S1))) / 100; % 15.00-32.00
ct_N_S1      = (1500 + floor(1701 * u_S1_N(rows_S1))) / 100;      % 15.00-32.00

% Table S2 (47 wild-type samples) uses entries 1-47 of each column.
rows_S2 = 1:47;
age_S2       = floor(19 + 60 * u_S2_age(rows_S2));             % integers 19-78
ct_orf1ab_S2 = (1500 + floor(1601 * u_S2_orf1ab(rows_S2))) / 100; % 15.00-31.00
ct_N_S2      = (1500 + floor(1601 * u_S2_N(rows_S2))) / 100;      % 15.00-31.00

% Columns No, Age, RT-qPCR Ct (orf1ab gene), RT-qPCR Ct (N gene).
table_S1 = [(1:82)', age_S1(:), ct_orf1ab_S1(:), ct_N_S1(:)];
table_S2 = [(1:47)', age_S2(:), ct_orf1ab_S2(:), ct_N_S2(:)];
```

- **Ages:** `floor(19 + 60u)`, whole numbers from 19 to 78. The published ages span exactly 19-78 in both tables.
- **Ct values:** an integer from 1500 to 3200 (Table S1) or 1500 to 3100 (Table S2), divided by 100. Equivalently, `15 + 17.01u` (S1) or `15 + 16.01u` (S2) truncated to two decimals. The PDF prints them without trailing zeros (`23.5`, `21`).
- **Stream positions:** one stream, seeded once. Each column takes 141 consecutive draws: Table S1 Ct (orf1ab) 141-281, Ct (N) 282-422, Age 423-563; Table S2 Age 564-610 (first 47 of 564-704), Ct (orf1ab) 828-874, Ct (N) 969-1015 (first 47 of 141 each). Table S1 uses the same 82 entries of each of its three columns (entries 1-45, 93-107 and 120-141).
- **Not generated here:** Gender/Sex, Variants and the row numbers.
- The paper does not say that these values were simulated.

Run and check it with the steps under "How to reproduce".

## Published vs generated values

Built from `compare.csv`; generated values are shown as printed (truncated to the printed precision, trailing zeros dropped).

<table>
<tr><th rowspan="2">Table</th><th rowspan="2">No</th><th colspan="2">Age</th><th colspan="2">RT-qPCR Ct (orf1ab gene)</th><th colspan="2">RT-qPCR Ct (N gene)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>S1</td><td>1</td><td>34</td><td>34</td><td>25.58</td><td>25.58</td><td>23.5</td><td>23.5</td></tr>
<tr><td>S1</td><td>2</td><td>28</td><td>28</td><td>20.96</td><td>20.96</td><td>23.16</td><td>23.16</td></tr>
<tr><td>S1</td><td>3</td><td>35</td><td>35</td><td>23.73</td><td>23.73</td><td>30.38</td><td>30.38</td></tr>
<tr><td>S1</td><td>4</td><td>45</td><td>45</td><td>21.83</td><td>21.83</td><td>25.37</td><td>25.37</td></tr>
<tr><td colspan="8">(rows omitted here; every row is in compare.csv)</td></tr>
<tr><td>S1</td><td>80</td><td>44</td><td>44</td><td>18.36</td><td>18.36</td><td>28.24</td><td>28.24</td></tr>
<tr><td>S1</td><td>81</td><td>72</td><td>72</td><td>15.51</td><td>15.51</td><td>22.2</td><td>22.2</td></tr>
<tr><td>S1</td><td>82</td><td>42</td><td>42</td><td>27.65</td><td>27.65</td><td>16.54</td><td>16.54</td></tr>
<tr><td>S2</td><td>1</td><td>65</td><td>65</td><td>18.66</td><td>18.66</td><td>19.08</td><td>19.08</td></tr>
<tr><td>S2</td><td>2</td><td>42</td><td>42</td><td>25.27</td><td>25.27</td><td>15.32</td><td>15.32</td></tr>
<tr><td>S2</td><td>3</td><td>67</td><td>67</td><td>22.75</td><td>22.75</td><td>29.78</td><td>29.78</td></tr>
<tr><td>S2</td><td>4</td><td>64</td><td>64</td><td>17.43</td><td>17.43</td><td>25.46</td><td>25.46</td></tr>
<tr><td colspan="8">(rows omitted here; every row is in compare.csv)</td></tr>
<tr><td>S2</td><td>45</td><td>19</td><td>19</td><td>21.77</td><td>21.77</td><td>28.47</td><td>28.47</td></tr>
<tr><td>S2</td><td>46</td><td>70</td><td>70</td><td>25.49</td><td>25.49</td><td>26.75</td><td>26.75</td></tr>
<tr><td>S2</td><td>47</td><td>55</td><td>55</td><td>26.57</td><td>26.57</td><td>24.14</td><td>24.14</td></tr>
</table>

## Supporting observations

`python checks.py`:

1. **Sample counts match the text.** Table S1 has 82 rows: 60 contain D614G and 67 contain N501Y (rows 1-45 D614G/N501Y, 46-60 D614G, 61-82 N501Y); Table S2 has 47 rows. These equal the paper's "n = 82", "n = 60", "n = 67" and "n = 47".
2. **Ranges.** Ages are 19-78 in both tables. Ct values are 15.26-31.26 (orf1ab) and 15.48-31.71 (N) in Table S1, and 15.12-30.44 and 15.32-30.96 in Table S2. All are below 35, as the paper states.
3. **The two Ct values of a sample are unrelated.** Pearson r between Ct (orf1ab) and Ct (N) of the same swab is 0.047 in Table S1 (n = 82) and -0.065 in Table S2 (n = 47). In the recipe they come from separate, independent columns of draws.
4. **Printing.** 22 of the 258 Ct cells are printed with fewer than two decimals (for example `23.5`, `30.3`); every one is a generated value whose last digit(s) are zero.
5. **Gender and Sex are not from this stream by a threshold.** For every start position 0-5858, no threshold on the draws separates M from F in Table S1 (with the S1 row pattern or with consecutive draws) or in Table S2. Table S1 has 38 M and 44 F; Table S2 21 M and 26 F.
6. **Skipped draws fall at the variant boundaries.** In each Table S1 column, row 45 (the last D614G/N501Y row) and row 46 (the first D614G row) are 48 draws apart (47 draws skipped), and row 60 (last D614G) and row 61 (first N501Y) are 13 apart (12 skipped).
7. **Truncated, not rounded.** Rounding `15 + 17u` to two decimals differs from 19 of 82 (orf1ab) and 18 of 82 (N) Table S1 cells, and rounding `15 + 16u` from 14 and 15 of 47 Table S2 cells; the truncated forms `(1500 + floor(1701u))/100` and `(1500 + floor(1601u))/100` differ from none.

## Not explained

- **Gender / Sex and Variants columns.** Not reproduced (observation 5 covers a threshold on this stream only); they may be recorded values or come from another generator or procedure.
- **Unused draws.** Draws 0-140, 705-827, and the entries of each 141-draw column that no table row uses (Table S1 entries 46-92 and 108-119; Table S2 entries 48-141) appear nowhere in the article or the Supporting Information tables that were checked. The 47 skipped entries between rows 45 and 46 equal the number of Table S2 rows, but Table S2's values do not come from them.
- **Why 141 draws per column.** Table S3 of the same Supporting Information lists "141 ovarian cancer patients"; whether this is related is not known.
- **Table S2's narrower Ct range** (`floor(1601u)` rather than `floor(1701u)`) is not explained.

## Open checks

- Confirm the program in MATLAB itself (`rng('default')`); here it was run in GNU Octave with MATLAB's seed-5489 state loaded, and the NumPy replay gives the same doubles.
- No earlier version (preprint or thesis) was found in a Europe PMC search by title phrase and authors.
- The figures of the clinical results (Figure 6) do not plot the Ages or Ct values and were not compared.

## Status

- Found with `rngdetect` version 0.6.1 (PMC Open Access supplementary-file screen of the Supporting Information PDF, 2026-12-20). The screen's replay kit claimed 349 of these cells (some page-split blocks overlapped); this repository reproduces all 387.
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Opus 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- MATLAB's default generator (`rng('default')`) is MT19937 seeded with 5489, producing 53-bit doubles from two 32-bit words, identical to NumPy's `RandomState(5489).random_sample()`. GNU Octave reaches the same stream after loading `mt19937_seed5489_state.txt` (the 624-word state plus position).
- The recipes are written with `floor(n * rand)`. In GNU Octave, `randi([1500 3200], 141, 1)` taken after the first 141 draws returns exactly `1500 + floor(1701 * rand)` for draws 141-281 (checked by `replay.m`), so the Ct columns could equally have been made with `randi(...)/100` and the ages with `randi([19 78])`. MATLAB's own `randi` was not checked.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | ADVS-12-2412680-s001.pdf [page 32], colum | `np.random.seed(5489)`, then `19 + 60 * np.random.random_sample(445)` | `rng('default')`, then `19 + 60 * rand(445, 1)` | 423–444 | 22 of 22 |
| F1B2 | ADVS-12-2412680-s001.pdf [page 32], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(163)` | `rng('default')`, then `15 + 17.01 * rand(163, 1)` | 141–162 | 22 of 22 |
| F1B3 | ADVS-12-2412680-s001.pdf [page 32], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(304)` | `rng('default')`, then `15 + 17.01 * rand(304, 1)` | 282–303 | 22 of 22 |
| F2B1 | ADVS-12-2412680-s001.pdf [page 33], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(186)` | `rng('default')`, then `15 + 17.01 * rand(186, 1)` | 163–185 | 23 of 23 |
| F2B2 | ADVS-12-2412680-s001.pdf [page 33], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(327)` | `rng('default')`, then `15 + 17.01 * rand(327, 1)` | 304–326 | 23 of 23 |
| F2B3 | ADVS-12-2412680-s001.pdf [page 33], colum | `np.random.seed(5489)`, then `19 + 60 * np.random.random_sample(468)` | `rng('default')`, then `19 + 60 * rand(468, 1)` | 445–467 | 23 of 23 |
| F2B4 | ADVS-12-2412680-s001.pdf [page 33], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(186)` | `rng('default')`, then `15 + 17.01 * rand(186, 1)` | 173–185 | 13 of 13 |
| F3B1 | ADVS-12-2412680-s001.pdf [page 34], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(248)` | `rng('default')`, then `15 + 17.01 * rand(248, 1)` | 235–247 | 13 of 13 |
| F3B2 | ADVS-12-2412680-s001.pdf [page 34], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(389)` | `rng('default')`, then `15 + 17.01 * rand(389, 1)` | 376–388 | 13 of 13 |
| F3B3 | ADVS-12-2412680-s001.pdf [page 34], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(272)` | `rng('default')`, then `15 + 17.01 * rand(272, 1)` | 260–271 | 12 of 12 |
| F3B4 | ADVS-12-2412680-s001.pdf [page 34], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(413)` | `rng('default')`, then `15 + 17.01 * rand(413, 1)` | 401–412 | 12 of 12 |
| F4B1 | ADVS-12-2412680-s001.pdf [page 35], colum | `np.random.seed(5489)`, then `15 + 16.01 * np.random.random_sample(840)` | `rng('default')`, then `15 + 16.01 * rand(840, 1)` | 828–839 | 12 of 12 |
| F4B2 | ADVS-12-2412680-s001.pdf [page 35], colum | `np.random.seed(5489)`, then `15 + 16.01 * np.random.random_sample(981)` | `rng('default')`, then `15 + 16.01 * rand(981, 1)` | 969–980 | 12 of 12 |
| F4B3 | ADVS-12-2412680-s001.pdf [page 35], colum | `np.random.seed(5489)`, then `14.99 + 17.02 * np.random.random_sample(282)` | `rng('default')`, then `14.99 + 17.02 * rand(282, 1)` | 272–281 | 10 of 10 |
| F4B4 | ADVS-12-2412680-s001.pdf [page 35], colum | `np.random.seed(5489)`, then `15 + 17.01 * np.random.random_sample(423)` | `rng('default')`, then `15 + 17.01 * rand(423, 1)` | 413–422 | 10 of 10 |
| F5B1 | ADVS-12-2412680-s001.pdf [page 36], colum | `np.random.seed(5489)`, then `19 + 60 * np.random.random_sample(601)` | `rng('default')`, then `19 + 60 * rand(601, 1)` | 576–600 | 25 of 25 |
| F5B2 | ADVS-12-2412680-s001.pdf [page 36], colum | `np.random.seed(5489)`, then `15 + 16.01 * np.random.random_sample(865)` | `rng('default')`, then `15 + 16.01 * rand(865, 1)` | 840–864 | 25 of 25 |
| F5B3 | ADVS-12-2412680-s001.pdf [page 36], colum | `np.random.seed(5489)`, then `15 + 16.01 * np.random.random_sample(1006)` | `rng('default')`, then `15 + 16.01 * rand(1006, 1)` | 981–1005 | 25 of 25 |
| F5B4 | ADVS-12-2412680-s001.pdf [page 36], colum | `np.random.seed(5489)`, then `14.99 + 16.01 * np.random.random_sample(852)` | `rng('default')`, then `14.99 + 16.01 * rand(852, 1)` | 840–851 | 12 of 12 |
| F6B1 | ADVS-12-2412680-s001.pdf [page 37], colum | `np.random.seed(5489)`, then `15 + 16.01 * np.random.random_sample(875)` | `rng('default')`, then `15 + 16.01 * rand(875, 1)` | 865–874 | 10 of 10 |
| F6B2 | ADVS-12-2412680-s001.pdf [page 37], colum | `np.random.seed(5489)`, then `14.99 + 16.01 * np.random.random_sample(1016)` | `rng('default')`, then `14.99 + 16.01 * rand(1016, 1)` | 1006–1015 | 10 of 10 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this description |
| `table_s1.csv`, `table_s2.csv` | Tables S1 and S2 transcribed from the Supporting Information PDF |
| `replay.py` | NumPy replay of all 387 Age and Ct cells; writes `compare.csv` |
| `replay.m`, `mt19937_seed5489_state.txt` | the same recipe in MATLAB / GNU Octave, and Octave's seed-5489 state |
| `checks.py` | supporting observations 1-7 |
| `compare.csv` | stream position, published, generated and difference for every cell |
| `requirements.txt` | Python requirements |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
octave --no-gui --quiet replay.m
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgements). "This work was supported by the National Natural Science Foundation of China (32271521, 31971361), the State Key Research Development Program of China (2022YFC2603902), the Fundamental Research Funds for the Central Universities (PT2406), and the Open Research Funds of the State Key Laboratory of Natural and Biomimetic Drugs (PT2406)."
