# Credits

The Metabolism page draws on Escher's maps of *E. coli* metabolism, shipped in
`src/viva_wholecell_explorer_builders/v2ecoli/escher_maps/` under their own MIT licence (© The Regents of the
University of California; see the `LICENSE` file there), from [escher/escher.github.io](https://github.com/escher/escher.github.io).
Escher: King ZA, Dräger A, Ebrahim A, Sonnenschein N, Lewis NE, Palsson BO (2015). Escher: a web application for
building, sharing, and embedding data-rich visualizations of biological pathways. *PLoS Comput Biol* 11(8): e1004321.
[doi:10.1371/journal.pcbi.1004321](https://doi.org/10.1371/journal.pcbi.1004321)

The Metabolism page's map of all reactions follows the way KEGG's global map of metabolic pathways is drawn
([map01100](https://www.kegg.jp/pathway/map01100)): reactions as lines between metabolites, and each class of
metabolism in its own colour and region. The drawing is the Explorer's own, made from the model's network; no KEGG
map or data is included. KEGG: Kanehisa M, Goto S (2000). KEGG: Kyoto Encyclopedia of Genes and Genomes. *Nucleic
Acids Res* 28(1): 27–30. [doi:10.1093/nar/28.1.27](https://doi.org/10.1093/nar/28.1.27)

Each section of that map, and each section opened on its own, is laid out by the method of Karp and Paley and of
Becker and Rojas: a loop of reactions drawn as a circle, the rest in layers (`network_map.py`). Karp PD, Paley SM
(1994). Automated drawing of metabolic pathways. *Proceedings of the Third International Conference on
Bioinformatics and Genome Research*. Becker MY, Rojas I (2001). A graph layout algorithm for drawing metabolic
pathways. *Bioinformatics* 17(5): 461–467. Its lines and metabolites are drawn the way Escher draws them (above).

The Cell player's slice is drawn in the manner of David S. Goodsell's paintings of the inside of cells: a slice through
the cell, crowded with its large molecules drawn to scale, each kind in its own colour. The drawing is the Explorer's
own, made from the run's counts and the model's declared sizes; no artwork of his is included. Goodsell DS (1991).
Inside a living cell. *Trends Biochem Sci* 16: 203–206. Goodsell DS (2009). *The Machinery of Life*, 2nd ed. Springer.

The slice's sizes, as v2ecoli declares them: the 70S ribosome 21 nm across, and so the slice's thickness
([BioNumbers BNID 102320](https://bionumbers.hms.harvard.edu/bionumber.aspx?id=102320); Milo R, Jorgensen P, Moran U,
Weber G, Springer M (2010). BioNumbers—the database of key numbers in molecular and cell biology. *Nucleic Acids Res*
38: D750–D753); RNA polymerase holoenzyme about 100 × 100 × 160 Å, drawn 15 nm across (Darst SA, Kubalek EW,
Kornberg RD (1989). Three-dimensional structure of Escherichia coli RNA polymerase holoenzyme determined by electron
crystallography. *Nature* 340: 730–732).
