# The Chen-Lih-Wu conjecture for maximum degree five

Qian Peng and Peiwei Wu · 9 December 2026 · Version 1.0.0

Every connected finite simple graph of maximum degree at most five admits a proper five-coloring with color classes differing in size by at most one, except for the complete graph on six vertices and the complete bipartite graph with two parts of size five. The paper proves the result for every graph order.

Correspondence goes to Qian Peng at qianpeng@student.unimelb.edu.au. Author identifiers are [Qian Peng's ORCID](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu's ORCID](https://orcid.org/0009-0008-3096-1669).

## Manuscript

[Read the paper](equitable_5coloring.pdf) or [open the self-contained LaTeX source](equitable_5coloring.tex). Section 1 gives the precise reductions from Kierstead and Kostochka. Section 2 treats two inaccessible classes by triangle reduction and redistribution. Section 3 treats one inaccessible class by path switches, Hall's theorem and a cycle of recolorings.

2020 Mathematics Subject Classification 05C15. Keywords include equitable coloring, maximum degree, the Chen-Lih-Wu conjecture and graph recoloring.

## Reproducing the finite checks

Run the following commands in the extracted directory. Python 3.8 or newer suffices. The verifier uses the standard library in one process and one thread. Its output is deterministic.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 verify_clw_d5.py --output reproduced.json
cmp verification_summary.json reproduced.json
~~~

The default output is `verification_summary.json`. A failed check raises an exception before replacing the summary. The general theorem is proved analytically. The [standalone verifier](verify_clw_d5.py) and its [recorded results](verification_summary.json) cover the following finite claims.

| Claim | Exhaustive range or constructive test |
| --- | --- |
| Triangle lifting, Lemma 2.1 | All 64 triples of forbidden colors. Ten boundary graphs also test existing edges, shortening a six-cycle, joining separate path pieces, coincident exterior neighbors, missing neighbors and outside colors. |
| Two solo neighbors, Lemma 2.2 | All 328 isomorphism types at odd orders 3 through 13. All 45,936 independent triples, 17,675 independent pairs without a third neighbor, and 97,989 ways to specify a pair and an eligible third neighbor. |
| Rerooting, Lemma 3.1 | All 4,096 labeled loopless digraphs on four vertices, with a fixed root. Of 2,432 root-reachable digraphs, 384 require rerooting to obtain two leaves. Every one-leaf spanning in-tree is tested. |
| Published basic graphs | Every proper coloring with five labeled colors of $F_1=C_5[K_2]$ and three labeled colors of $F_5$ through $F_{10}$, as drawn in KK12, Figures 1 and 2. For $K_{3,3}$, all six orders of the sizes 1, 2, 3 and all six possible ends of the external edge are tested. |
| Two inaccessible classes | The $K_{4,5}-e$ incidence construction at class size 9, and three nested triangles at class size 11. Each nested step inserts an edge from the reserve. All three Phase 2 completions are lifted through all three triangles, including the completion that exports a marked center. |
| One inaccessible class | Subdivided $K_4$ cores at class size 23 and theta cores at class size 24. Both single-terminal examples resist every initial export from their sole leaf. After rerooting, the former uses six path switches. Complementary choices of helper leaf give explicit deficient path families for all nine ordered full-class-to-target pairs at each size. Each Hall example checks at least four witnesses per target, disjoint large-class neighborhoods of heavy vertices and an equitable coloring after each tested rotation. |

In the multicore certificates, accessible-class indices are 0 (small) and 1, 2, 3 (full). Index 4 denotes the large class. The two cyclic assignments of helper leaves per size cover each prescribed target by a Hall certificate with six paths, a union of five candidate vertices and four saturated vertices. Each of the four assignments also tests all ten cycles supported by its chosen heavy vertices, covering lengths two, three and four. Color certificates use values 1 through 5 in vertex order. The JSON contains one equitable coloring for each cycle length per assignment.

## Building and citing

Tectonic compiles the source with its bibliography and both TikZ figures embedded.

~~~sh
tectonic equitable_5coloring.tex
~~~

Cite the manuscript as Qian Peng and Peiwei Wu, *The Chen-Lih-Wu conjecture for maximum degree five*, 9 December 2026. [Citation metadata](CITATION.cff) · [Zenodo deposit metadata](.zenodo.json)

The Zenodo file contains the InvenioRDM `metadata` object for a direct deposit, with empty affiliation arrays for both authors. The checksum manifest inside the archive covers the eight payload files. The manifest distributed beside the archive also includes the archive checksum.

## License

The manuscript, figures, documentation and verification summary are available under CC BY 4.0. The Python verifier is available under the MIT License. [License terms](LICENSE)
