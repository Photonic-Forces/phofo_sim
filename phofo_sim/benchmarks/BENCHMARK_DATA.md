# Benchmark data from the papers

Values read from the papers in the Zotero library on 6 November 2026, as input for `references.toml`.
Every value has its location in the paper.

The file is in ten parts by subject ([Contents](#contents)), with an index of every paper and design below it.

Labels:
- **DESIGN**: nominal geometry as published.
- **SEM**: geometry measured on fabricated devices.
- **SIM**: the paper's own simulation.
- **MEAS**: measured on a device.
- **[fig]**: read off a plot, a few % uncertain.
- **[derived]**: our arithmetic, not printed.

Page numbers are journal pages unless noted. The PDFs are password-protected for the Read tool, so the text was
extracted with `pdftotext`. The cited numbers were spot-checked against that text.

The papers on prestressed mechanics ([Part
4](#part-4-prestressed-mechanics-stressed-silicon-nitride-and-released-films)) were read on 16 November 2026, six of
them from their arXiv versions: their locations are sections, figures and equations, not journal pages. Reinhardt 2016,
Shin 2022 and Bereyhi 2022, at the end of Part 4, were read on 17 November 2026 from the PDFs of their arXiv versions
(v4, v2, v3) with `pdftotext` and rendered pages. The photothermal and thermo-optic papers ([Part
5](#part-5-photothermal-forces-heat-and-thermo-optics)) were read on 23 and 24 November 2026, with their supplements and
data sets. The papers on heat in time and nanoparticles ([Part 6](#part-6-heat-in-time-and-nanoparticles)) were read on
11 and 12 December 2026, with the supplements they have. The dissipative coupling ([Part
7](#part-7-dissipative-coupling-the-complex-g0)) was read on 11 and 12 December 2026 from Primo 2020's data sets and
models. The piezoelectric devices ([Part 8](#part-8-piezoelectric-devices-15-december-2026)) were read on 15
December 2026 with their supplements, Stockill 2022 from its arXiv version. The metals with ε(ω) ([Part
10](#part-10-metals-with-εω-29-december-2026)) were read on 29 December 2026 from the arXiv versions, with `pdftotext` and rendered
pages.

## Contents

<!-- contents: start -->
- [Index](#index)
- [Data repositories](#data-repositories)
- [Part 1. Materials](#part-1-materials)
  - [Silicon material parameters](#silicon-material-parameters)
    - [Papers against the group's earlier models](#papers-against-the-groups-earlier-models)
    - [Temperature dependence](#temperature-dependence)
    - [Photoelastic constants: independent sources](#photoelastic-constants-independent-sources)
  - [Silicon thermal constants: the measurements (24 November 2026)](#silicon-thermal-constants-the-measurements-24-november-2026)
  - [Silicon thermal conductivity of films and wires (8 December 2026)](#silicon-thermal-conductivity-of-films-and-wires-8-december-2026)
  - [Materials for heat in time and nanoparticles (11 December 2026)](#materials-for-heat-in-time-and-nanoparticles-11-december-2026)
  - [Diamond (15 December 2026)](#diamond-15-december-2026)
    - [Thermal constants: the reference against the papers](#thermal-constants-the-reference-against-the-papers)
    - [Optical constants](#optical-constants)
    - [Other constants](#other-constants)
  - [Piezoelectric and electro-optic constants (15 December 2026)](#piezoelectric-and-electro-optic-constants-15-december-2026)
  - [Surface acoustic waves (15 December 2026)](#surface-acoustic-waves-15-december-2026)
  - [Piezoelectric constants from secondary tables (15 December 2026)](#piezoelectric-constants-from-secondary-tables-15-december-2026)
  - [Piezoelectric statics (15 December 2026)](#piezoelectric-statics-15-december-2026)
  - [PZT-4 cube (15 December 2026)](#pzt-4-cube-15-december-2026)
  - [ZX-cut LiNbO3 plate (15 December 2026)](#zx-cut-linbo3-plate-15-december-2026)
  - [Joshi & Jin, J. Appl. Phys. 70, 4113 (1991), doi 10.1063/1.349133](#joshi--jin-j-appl-phys-70-4113-1991-doi-1010631349133)
  - [Kuznetsova et al., IEEE TUFFC 48, 322 (2001), doi 10.1109/58.896145](#kuznetsova-et-al-ieee-tuffc-48-322-2001-doi-10110958896145)
  - [Kunkel, Locke & Pikeroen, IEEE TUFFC 37, 316 (1990), doi 10.1109/58.56492](#kunkel-locke--pikeroen-ieee-tuffc-37-316-1990-doi-1011095856492)
  - [Benjeddou, Trindade & Ohayon, Smart Mater. Struct. 9, 328 (2000), doi 10.1088/0964-1726/9/3/313](#benjeddou-trindade--ohayon-smart-mater-struct-9-328-2000-doi-1010880964-172693313)
- [Part 2. Photonic and phononic crystal cavities](#part-2-photonic-and-phononic-crystal-cavities)
  - [Defect tapers](#defect-tapers)
  - [Chan et al., APL 101, 081115 (2012), doi 10.1063/1.4747726](#chan-et-al-apl-101-081115-2012-doi-10106314747726)
  - [Ren et al., Nat. Commun. 11, 3373 (2020), doi 10.1038/s41467-020-17182-9](#ren-et-al-nat-commun-11-3373-2020-doi-101038s41467-020-17182-9)
  - [Kersul et al., APL Photonics 8, 056112 (2023), doi 10.1063/5.0135407](#kersul-et-al-apl-photonics-8-056112-2023-doi-10106350135407)
  - [Chen et al., Nat. Commun. 17, 1187 (2026), doi 10.1038/s41467-025-67956-2](#chen-et-al-nat-commun-17-1187-2026-doi-101038s41467-025-67956-2)
  - [Safavi-Naeini et al., PRL 112, 153603 (2014), doi 10.1103/PhysRevLett.112.153603](#safavi-naeini-et-al-prl-112-153603-2014-doi-101103physrevlett112153603)
  - [Safavi-Naeini and Painter, Opt. Express 18, 14926 (2010), doi 10.1364/OE.18.014926](#safavi-naeini-and-painter-opt-express-18-14926-2010-doi-101364oe18014926)
  - [Balram et al., Optica 1, 414 (2014), doi 10.1364/OPTICA.1.000414](#balram-et-al-optica-1-414-2014-doi-101364optica1000414)
  - [Pennec et al., AIP Advances 1, 041901 (2011), doi 10.1063/1.3675799](#pennec-et-al-aip-advances-1-041901-2011-doi-10106313675799)
  - [The group's earlier models: effective mass](#the-groups-earlier-models-effective-mass)
  - [The group's published sliced nanobeams](#the-groups-published-sliced-nanobeams)
  - [Notes for `published-dimensions.tex`](#notes-for-published-dimensionstex)
- [Part 3. Zippers](#part-3-zippers)
  - [Chan et al., Opt. Express 17, 3802 (2009), doi 10.1364/OE.17.003802 (zipper design)](#chan-et-al-opt-express-17-3802-2009-doi-101364oe17003802-zipper-design)
  - [Eichenfield et al., Nature 459, 550 (2009), doi 10.1038/nature08061, with SI](#eichenfield-et-al-nature-459-550-2009-doi-101038nature08061-with-si)
- [Part 4. Prestressed mechanics: stressed silicon nitride and released films](#part-4-prestressed-mechanics-stressed-silicon-nitride-and-released-films)
  - [Unterreithmeier, Faust and Kotthaus, PRL 105, 027205 (2010), doi 10.1103/PhysRevLett.105.027205, arXiv 1003.1868](#unterreithmeier-faust-and-kotthaus-prl-105-027205-2010-doi-101103physrevlett105027205-arxiv-10031868)
  - [Fedorov et al., PRB 99, 054107 (2019), doi 10.1103/PhysRevB.99.054107, arXiv 1807.07086](#fedorov-et-al-prb-99-054107-2019-doi-101103physrevb99054107-arxiv-180707086)
  - [Tsaturyan et al., Nat. Nanotechnol. 12, 776 (2017), doi 10.1038/nnano.2017.101, arXiv 1608.00937](#tsaturyan-et-al-nat-nanotechnol-12-776-2017-doi-101038nnano2017101-arxiv-160800937)
  - [Ghadimi et al., Science 360, 764 (2018), doi 10.1126/science.aar6939, arXiv 1711.06247](#ghadimi-et-al-science-360-764-2018-doi-101126scienceaar6939-arxiv-171106247)
  - [Capelle et al., Appl. Phys. Lett. 110, 181106 (2017), doi 10.1063/1.4982876, arXiv 1702.01732](#capelle-et-al-appl-phys-lett-110-181106-2017-doi-10106314982876-arxiv-170201732)
  - [Sadeghi et al., J. Appl. Phys. 126, 165108 (2019), doi 10.1063/1.5111712, arXiv 1905.06730](#sadeghi-et-al-j-appl-phys-126-165108-2019-doi-10106315111712-arxiv-190506730)
  - [Babaei Gavan et al., J. Micromech. Microeng. 19, 035003 (2009), doi 10.1088/0960-1317/19/3/035003](#babaei-gavan-et-al-j-micromech-microeng-19-035003-2009-doi-1010880960-1317193035003)
  - [Iwase et al., J. Micromech. Microeng. 22, 065028 (2012), doi 10.1088/0960-1317/22/6/065028](#iwase-et-al-j-micromech-microeng-22-065028-2012-doi-1010880960-1317226065028)
  - [Hui et al., Microsyst. Nanoeng. 12, 132 (2026), doi 10.1038/s41378-026-01277-2](#hui-et-al-microsyst-nanoeng-12-132-2026-doi-101038s41378-026-01277-2)
  - [Reinhardt et al., Phys. Rev. X 6, 021001 (2016), doi 10.1103/PhysRevX.6.021001, arXiv 1511.01769v4](#reinhardt-et-al-phys-rev-x-6-021001-2016-doi-101103physrevx6021001-arxiv-151101769v4)
  - [Shin et al., Adv. Mater. 34, 2106248 (2022), doi 10.1002/adma.202106248, arXiv 2108.04809v2](#shin-et-al-adv-mater-34-2106248-2022-doi-101002adma202106248-arxiv-210804809v2)
  - [Bereyhi et al., Nat. Commun. 13, 3097 (2022), doi 10.1038/s41467-022-30586-z, arXiv 2103.09785v3](#bereyhi-et-al-nat-commun-13-3097-2022-doi-101038s41467-022-30586-z-arxiv-210309785v3)
- [Part 5. Photothermal forces, heat and thermo-optics](#part-5-photothermal-forces-heat-and-thermo-optics)
  - [Primo et al., APL Photonics 6, 086101 (2021), doi 10.1063/5.0055201, with SI; data Zenodo 5076558](#primo-et-al-apl-photonics-6-086101-2021-doi-10106350055201-with-si-data-zenodo-5076558)
  - [Jansen, Kersul and Verhagen, ACS Photonics (2026), doi 10.1021/acsphotonics.5c03092, with SI](#jansen-kersul-and-verhagen-acs-photonics-2026-doi-101021acsphotonics5c03092-with-si)
  - [Ortiz et al., Phys. Rev. A 109, 023504 (2024), doi 10.1103/PhysRevA.109.023504, arXiv 2401.04557; data Zenodo 10477620](#ortiz-et-al-phys-rev-a-109-023504-2024-doi-101103physreva109023504-arxiv-240104557-data-zenodo-10477620)
  - [Burek et al., Optica 3, 1404 (2016), doi 10.1364/OPTICA.3.001404](#burek-et-al-optica-3-1404-2016-doi-101364optica3001404)
  - [Heat along the curves and thermo-optics: Hauer 2019, Eichenfield 2009 (24 November 2026)](#heat-along-the-curves-and-thermo-optics-hauer-2019-eichenfield-2009-24-november-2026)
  - [The thermo-optic shift per absorbed watt and the bistability (24 November 2026)](#the-thermo-optic-shift-per-absorbed-watt-and-the-bistability-24-november-2026)
  - [Heat in time: Shayduk & Gaal 2020 (11 December 2026)](#heat-in-time-shayduk--gaal-2020-11-december-2026)
  - [Not recorded](#not-recorded)
- [Part 6. Heat in time and nanoparticles](#part-6-heat-in-time-and-nanoparticles)
  - [The cases and their sources](#the-cases-and-their-sources)
  - [Exact solutions from the literature](#exact-solutions-from-the-literature)
  - [Kanellopulos et al., Microsyst. Nanoeng. 11, 28 (2025), doi 10.1038/s41378-025-00879-6, arXiv 2406.03295](#kanellopulos-et-al-microsyst-nanoeng-11-28-2025-doi-101038s41378-025-00879-6-arxiv-240603295)
  - [Baffou & Rigneault, PRB 84, 035415 (2011), doi 10.1103/PhysRevB.84.035415](#baffou--rigneault-prb-84-035415-2011-doi-101103physrevb84035415)
  - [Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002), doi 10.1021/jp020581+](#hu--hartland-j-phys-chem-b-106-7029-2002-doi-101021jp020581)
  - [Ekici et al., J. Phys. D 41, 185501 (2008), doi 10.1088/0022-3727/41/18/185501](#ekici-et-al-j-phys-d-41-185501-2008-doi-1010880022-37274118185501)
  - [Zograf et al., Nano Lett. 17, 2945 (2017), doi 10.1021/acs.nanolett.7b00183](#zograf-et-al-nano-lett-17-2945-2017-doi-101021acsnanolett7b00183)
  - [Fiedler et al., ACS Photonics 12, 5668 (2025), doi 10.1021/acsphotonics.5c01417, with SI](#fiedler-et-al-acs-photonics-12-5668-2025-doi-101021acsphotonics5c01417-with-si)
  - [Setoura et al., ACS Nano 7, 7874 (2013), doi 10.1021/nn402863s, with SI](#setoura-et-al-acs-nano-7-7874-2013-doi-101021nn402863s-with-si)
  - [Barella et al., ACS Nano 15, 2458 (2021), doi 10.1021/acsnano.0c06185, arXiv 2108.10954](#barella-et-al-acs-nano-15-2458-2021-doi-101021acsnano0c06185-arxiv-210810954)
  - [Rouxel et al., J. Phys. Chem. C 124, 15625 (2020), doi 10.1021/acs.jpcc.0c04709](#rouxel-et-al-j-phys-chem-c-124-15625-2020-doi-101021acsjpcc0c04709)
  - [Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023), doi 10.1021/acs.jpclett.3c00653](#panais-et-al-j-phys-chem-lett-14-5343-2023-doi-101021acsjpclett3c00653)
  - [Panais et al., Nanoscale 16, 12071 (2024), doi 10.1039/d4nr01060d](#panais-et-al-nanoscale-16-12071-2024-doi-101039d4nr01060d)
  - [Park et al., J. Phys. Chem. C 116, 26335 (2012), doi 10.1021/jp308130d](#park-et-al-j-phys-chem-c-116-26335-2012-doi-101021jp308130d)
  - [Duh et al., Nat. Commun. 11, 4101 (2020), doi 10.1038/s41467-020-17846-6](#duh-et-al-nat-commun-11-4101-2020-doi-101038s41467-020-17846-6)
  - [Tseng et al., arXiv 2307.01490 (2023): not used](#tseng-et-al-arxiv-230701490-2023-not-used)
  - [Not recorded in Part 6](#not-recorded-in-part-6)
- [Part 7. Dissipative coupling: the complex g0](#part-7-dissipative-coupling-the-complex-g0)
  - [Sign conventions for the complex coupling](#sign-conventions-for-the-complex-coupling)
  - [Primo et al., PRL 125, 233601 (2020), doi 10.1103/PhysRevLett.125.233601; data Zenodo 3981647](#primo-et-al-prl-125-233601-2020-doi-101103physrevlett125233601-data-zenodo-3981647)
  - [Wu et al., PRX 4, 021052 (2014), doi 10.1103/PhysRevX.4.021052](#wu-et-al-prx-4-021052-2014-doi-101103physrevx4021052)
  - [Wu, Gurioli and Lalanne, ACS Photonics 8, 1522 (2021), doi 10.1021/acsphotonics.1c00336](#wu-gurioli-and-lalanne-acs-photonics-8-1522-2021-doi-101021acsphotonics1c00336)
- [Part 8. Piezoelectric devices (15 December 2026)](#part-8-piezoelectric-devices-15-december-2026)
  - [Arrangoiz-Arriola et al., PRX 8, 031007 (2018), doi 10.1103/PhysRevX.8.031007](#arrangoiz-arriola-et-al-prx-8-031007-2018-doi-101103physrevx8031007)
  - [Jiang et al., Optica 6, 845 (2019), doi 10.1364/OPTICA.6.000845](#jiang-et-al-optica-6-845-2019-doi-101364optica6000845)
  - [Jiang et al., Nat. Commun. 11, 1166 (2020), doi 10.1038/s41467-020-14863-3](#jiang-et-al-nat-commun-11-1166-2020-doi-101038s41467-020-14863-3)
  - [Dahmani et al., PR Applied 13, 024069 (2020), doi 10.1103/PhysRevApplied.13.024069](#dahmani-et-al-pr-applied-13-024069-2020-doi-101103physrevapplied13024069)
  - [Shao et al., Optica 6, 1498 (2019), doi 10.1364/OPTICA.6.001498](#shao-et-al-optica-6-1498-2019-doi-101364optica6001498)
  - [Sarabalis et al., APL Photonics 5, 086104 (2020), doi 10.1063/5.0012288](#sarabalis-et-al-apl-photonics-5-086104-2020-doi-10106350012288)
  - [Weaver et al., Nat. Nanotechnol. 19, 166 (2024), doi 10.1038/s41565-023-01515-y](#weaver-et-al-nat-nanotechnol-19-166-2024-doi-101038s41565-023-01515-y)
  - [Chiappina et al., Opt. Express 31, 22914 (2023), doi 10.1364/OE.493532](#chiappina-et-al-opt-express-31-22914-2023-doi-101364oe493532)
  - [Mirhosseini et al., Nature 588, 599 (2020), doi 10.1038/s41586-020-3038-6](#mirhosseini-et-al-nature-588-599-2020-doi-101038s41586-020-3038-6)
  - [Stockill et al., Nat. Commun. 13, 6583 (2022), doi 10.1038/s41467-022-34338-x, arXiv 2107.04433v2](#stockill-et-al-nat-commun-13-6583-2022-doi-101038s41467-022-34338-x-arxiv-210704433v2)
  - [Bochmann et al., Nat. Phys. 9, 712 (2013), doi 10.1038/nphys2748](#bochmann-et-al-nat-phys-9-712-2013-doi-101038nphys2748)
  - [Han, Zou & Tang, PRL 117, 123603 (2016), doi 10.1103/PhysRevLett.117.123603](#han-zou--tang-prl-117-123603-2016-doi-101103physrevlett117123603)
  - [Chu et al., Science 358, 199 (2017), doi 10.1126/science.aao1511](#chu-et-al-science-358-199-2017-doi-101126scienceaao1511)
- [Part 10. Metals with ε(ω) (29 December 2026)](#part-10-metals-with-εω-29-december-2026)
  - [Lalanne et al., JOSA A 36, 686 (2019), doi 10.1364/JOSAA.36.000686, arXiv 1811.11751](#lalanne-et-al-josa-a-36-686-2019-doi-101364josaa36000686-arxiv-181111751)
  - [Sauvan et al., PRL 110, 237401 (2013), doi 10.1103/PhysRevLett.110.237401, arXiv 1304.8110](#sauvan-et-al-prl-110-237401-2013-doi-101103physrevlett110237401-arxiv-13048110)
  - [Metals with ε(ω), read but not used](#metals-with-εω-read-but-not-used)
<!-- contents: end -->

Section titles are referred to from the code (`BENCHMARK_DATA.md, "Defect tapers"` and the like): keep them when
editing.

## Index

**How complete the geometry is** decides how strict a benchmark can be. A paper that does not publish the full
geometry can only be matched to the accuracy of our reconstruction of it.

| Paper | Part | Online | Geometry published | Best use |
| --- | --- | --- | --- | --- |
| [Asheghi 1998](#silicon-thermal-conductivity-of-films-and-wires-8-december-2026) | 1 | [doi 10.1115/1.2830059](https://doi.org/10.1115/1.2830059) | SOI layers by thickness; purity; no lateral geometry needed | Silicon k along films of 0.42-1.6 µm, 20-300 K (experimental phonon model) |
| [Ju & Goodson 1999](#silicon-thermal-conductivity-of-films-and-wires-8-december-2026) | 1 | [doi 10.1063/1.123994](https://doi.org/10.1063/1.123994) | SOI layers by thickness | Silicon k along films of 74-240 nm at 300 K (experimental phonon model) |
| [Bourgeois 2007](#silicon-thermal-conductivity-of-films-and-wires-8-december-2026) | 1 | [arXiv cond-mat/0608705](https://arxiv.org/abs/cond-mat/0608705) | Wire cross-section and length | Silicon wire at 1.3-4 K (reported, not compared) |
| [Chan 2012](#chan-et-al-apl-101-081115-2012-doi-10106314747726) | 2 | [doi 10.1063/1.4747726](https://doi.org/10.1063/1.4747726) | Unit cells complete. Cavity taper only as a plot | Unit-cell bands (strict). Cavity (loose, taper reconstructed) |
| [Ren 2020](#ren-et-al-nat-commun-11-3373-2020-doi-101038s41467-020-17182-9) | 2 | [doi 10.1038/s41467-020-17182-9](https://doi.org/10.1038/s41467-020-17182-9) | Snowflake in text, but rescaled afterwards (values not given). C-holes only as plots | Loose cross-check only |
| [Kersul 2023](#kersul-et-al-apl-photonics-8-056112-2023-doi-10106350135407) | 2 | [doi 10.1063/5.0135407](https://doi.org/10.1063/5.0135407) | Complete table (SEM-based) and taper formula. No optics values | Mechanics and g0 vs orientation |
| [Chen 2026](#chen-et-al-nat-commun-17-1187-2026-doi-101038s41467-025-67956-2) | 2 | [doi 10.1038/s41467-025-67956-2](https://doi.org/10.1038/s41467-025-67956-2) | Complete design table, taper formula, fillets, stretch | **Main snowflake cavity benchmark** |
| [Safavi-Naeini 2014](#safavi-naeini-et-al-prl-112-153603-2014-doi-101103physrevlett112153603) | 2 | [doi 10.1103/PhysRevLett.112.153603](https://doi.org/10.1103/PhysRevLett.112.153603) | Crystal in text (r ambiguous: 210 text, 200 in Fig. 1). Cavity taper only "3% quadratic" | Crystal band gaps |
| [Safavi-Naeini & Painter 2010](#safavi-naeini-and-painter-opt-express-18-14926-2010-doi-101364oe18014926) | 2 | [doi 10.1364/OE.18.014926](https://doi.org/10.1364/OE.18.014926) | Crystal, waveguide W and cavity (r_d, N_d, N_dWG), sharp corners, isotropic Si | Snowflake cavity, **moving-boundary g0 only** |
| [Balram 2014](#balram-et-al-optica-1-414-2014-doi-101364optica1000414) | 2 | [doi 10.1364/OPTICA.1.000414](https://doi.org/10.1364/OPTICA.1.000414) | Nanobeam geometry only as plots; disks by radius and thickness | MB/PE sign and magnitude |
| [Pennec 2011, Oudich 2014](#pennec-et-al-aip-advances-1-041901-2011-doi-10106313675799) | 2 | [doi 10.1063/1.3675799](https://doi.org/10.1063/1.3675799) | Corrugated nanobeam cell complete (w = a read from a drawing); Si orientation not given | Corrugated cell band gaps |
| [Leijssen 2017](#the-groups-published-sliced-nanobeams) | 2 | [doi 10.1038/ncomms16024](https://doi.org/10.1038/ncomms16024) | Not in the paper; complete in the group's files of the fabricated beam (unpublished; the clamp derived) | Sliced beam: optical mode, g0, m_eff, x_zpf against the paper's simulation |
| [La Gala 2022](#the-groups-published-sliced-nanobeams) | 2 | [doi 10.1088/1361-6463/ac569d](https://doi.org/10.1088/1361-6463/ac569d) | Not in the paper; complete in the layout of the fabricated devices (the group's files, unpublished; the slit and magnification of the measured devices not recorded) | Sliced beam on notches: differential and common modes against the measured |
| [Chan 2009 (zipper)](#chan-et-al-opt-express-17-3802-2009-doi-101364oe17003802-zipper-design) | 3 | [doi 10.1364/OE.17.003802](https://doi.org/10.1364/OE.17.003802) | Optical design complete. Mechanical model: pads, ν and how the stress entered not given; Table 1 not consistent with the stated Y, ρ and l | g_OM. MHz modes loose only (10 to 40%) |
| [Eichenfield 2009](#eichenfield-et-al-nature-459-550-2009-doi-101038nature08061-with-si) | 3, 5 | [doi 10.1038/nature08061](https://doi.org/10.1038/nature08061) | SEM dimensions, harmonic taper without formula | h1 FEM frequencies and static L_OM (loose: Chan 2009's model, its choices); measured L_OM; SI §V: R_th and γ_th of the heat ([Part 5](#part-5-photothermal-forces-heat-and-thermo-optics)) |
| [Unterreithmeier 2010](#unterreithmeier-faust-and-kotthaus-prl-105-027205-2010-doi-101103physrevlett105027205-arxiv-10031868) | 4 | [doi 10.1103/PhysRevLett.105.027205](https://doi.org/10.1103/PhysRevLett.105.027205); [arXiv 1003.1868](https://arxiv.org/abs/1003.1868) | SiN strings complete (E and σ fitted, no ν). Frequencies and Q only as a plot | Prestressed modes and dilution of a string small enough for 3D |
| [Fedorov 2019](#fedorov-et-al-prb-99-054107-2019-doi-101103physrevb99054107-arxiv-180707086) | 4 | [doi 10.1103/PhysRevB.99.054107](https://doi.org/10.1103/PhysRevB.99.054107); [arXiv 1807.07086](https://arxiv.org/abs/1807.07086) | Analytic relations and one full Si3N4 parameter set | Release of a non-uniform beam against a formula; which mode families are diluted |
| [Tsaturyan 2017](#tsaturyan-et-al-nat-nanotechnol-12-776-2017-doi-101038nnano2017101-arxiv-160800937) | 4 | [doi 10.1038/nnano.2017.101](https://doi.org/10.1038/nnano.2017.101); [arXiv 1608.00937](https://arxiv.org/abs/1608.00937) | Membrane unit cell complete but for ν. Defect only as a picture | Bloch bands with prestress (the gap, to 2%). Defect modes loose |
| [Ghadimi 2018](#ghadimi-et-al-science-360-764-2018-doi-101126scienceaar6939-arxiv-171106247) | 4 | [doi 10.1126/science.aar6939](https://doi.org/10.1126/science.aar6939); [arXiv 1711.06247](https://arxiv.org/abs/1711.06247) | Uniform crystal beam complete but for ρ. Tapers as a recipe with ranges | Thin-film model only (20 nm thick, mm long) |
| [Capelle 2017](#capelle-et-al-appl-phys-lett-110-181106-2017-doi-10106314982876-arxiv-170201732) | 4 | [doi 10.1063/1.4982876](https://doi.org/10.1063/1.4982876); [arXiv 1702.01732](https://arxiv.org/abs/1702.01732) | Film stress and ν. Ribbon and membrane geometry not given | The released stress field: σ(1 − ν), directions |
| [Sadeghi 2019](#sadeghi-et-al-j-appl-phys-126-165108-2019-doi-10106315111712-arxiv-190506730) | 4 | [doi 10.1063/1.5111712](https://doi.org/10.1063/1.5111712); [arXiv 1905.06730](https://arxiv.org/abs/1905.06730) | Material table; geometry by window length and clamp radius; results only as plots | The dilution post-processing (the same energy ratio) |
| [Babaei Gavan 2009](#babaei-gavan-et-al-j-micromech-microeng-19-035003-2009-doi-1010880960-1317193035003) | 4 | [doi 10.1088/0960-1317/19/3/035003](https://doi.org/10.1088/0960-1317/19/3/035003) | SiN cantilevers complete, with undercut distances and the length they add | The clamp line of an underetched film (no prestress) |
| [Iwase 2012](#iwase-et-al-j-micromech-microeng-22-065028-2012-doi-1010880960-1317226065028) | 4 | [doi 10.1088/0960-1317/22/6/065028](https://doi.org/10.1088/0960-1317/22/6/065028) | SOI beams complete: compressive stress, undercut, measured deflections | Buckling threshold and deflection of released silicon |
| [Hui 2026](#hui-et-al-microsyst-nanoeng-12-132-2026-doi-101038s41378-026-01277-2) | 4 | [doi 10.1038/s41378-026-01277-2](https://doi.org/10.1038/s41378-026-01277-2) | SOI wafer and oxide stress complete; widths only in micrographs; measured lifts tabulated (SI) | The oxide pushing through the anchor: cantilever and microbridge lifts, nothing fitted |
| [Reinhardt 2016](#reinhardt-et-al-phys-rev-x-6-021001-2016-doi-101103physrevx6021001-arxiv-151101769v4) | 4 | [doi 10.1103/PhysRevX.6.021001](https://doi.org/10.1103/PhysRevX.6.021001); [arXiv 1511.01769v4](https://arxiv.org/abs/1511.01769v4) | Trampoline by window, pad and tether width; thickness for one device; fillets as a rule without radii; what the 0.95 GPa is applied to, not said | Thin-film model: seven mode frequencies of one trampoline, simulated and measured within 1% |
| [Shin 2022](#shin-et-al-adv-mater-34-2106248-2022-doi-101002adma202106248-arxiv-210804809v2) | 4 | [doi 10.1002/adma.202106248](https://doi.org/10.1002/adma.202106248); [arXiv 2108.04809v2](https://arxiv.org/abs/2108.04809v2) | Spiderweb complete: six design parameters, fixed widths, overhang, fillets, clamp (two ambiguities of 1 to 2 µm) | **Main thin-film benchmark**: frequency and Q of a soft-clamped mode, simulated and measured |
| [Bereyhi 2022](#bereyhi-et-al-nat-commun-13-3097-2022-doi-101038s41467-022-30586-z-arxiv-210309785v3) | 4 | [doi 10.1038/s41467-022-30586-z](https://doi.org/10.1038/s41467-022-30586-z); [arXiv 2103.09785v3](https://arxiv.org/abs/2103.09785v3) | Binary-tree beams by l0, r_l, θ, N; widths for one device only. Trampolines only as pictures | Release of a stress-preserving tree, its string modes (1%), D_Q of the fundamental |
| [Primo 2021](#primo-et-al-apl-photonics-6-086101-2021-doi-10106350055201-with-si-data-zenodo-5076558) | 5 | [doi 10.1063/5.0055201](https://doi.org/10.1063/5.0055201) | Disk, pedestal and constants in the authors' model file; the pedestal outline not recorded | **Photothermal force** on a breathing mode, its convergence over thermal modes, G_θ |
| [Jansen 2026](#jansen-kersul-and-verhagen-acs-photonics-2026-doi-101021acsphotonics5c03092-with-si) | 5 | [doi 10.1021/acsphotonics.5c03092](https://doi.org/10.1021/acsphotonics.5c03092) | Complete (the fabrication design file) and the group's earlier table per thermal mode | **Photothermal force and backaction**; thermo-optic shift per watt per thermal mode |
| [Ortiz 2024](#ortiz-et-al-phys-rev-a-109-023504-2024-doi-101103physreva109023504-arxiv-240104557-data-zenodo-10477620) | 5 | [doi 10.1103/PhysRevA.109.023504](https://doi.org/10.1103/PhysRevA.109.023504); [arXiv 2401.04557](https://arxiv.org/abs/2401.04557) | Complete (Heat_Transfer.m) | Static heating in air: deformation and thermo-optic slopes, g0 |
| [Burek 2016](#burek-et-al-optica-3-1404-2016-doi-101364optica3001404) | 5 | [doi 10.1364/OPTICA.3.001404](https://doi.org/10.1364/OPTICA.3.001404) | Cells, etch angle and taper (Fig. 1, Fig. S3); cell counts from Ortiz 2024's Fig. 4a; beam length and n not given | Diamond cavity: optical, flapping and swelling modes, g0, x_zpf |
| [Hauer 2019](#heat-along-the-curves-and-thermo-optics-hauer-2019-eichenfield-2009-24-november-2026) | 5 | [doi 10.1103/PhysRevA.99.053803](https://doi.org/10.1103/PhysRevA.99.053803) | Claw by Table I; the anchor not shown | Heat with k and C_p as T³ from 4.2 K: steady T and τ |
| [Carmon 2004](#the-thermo-optic-shift-per-absorbed-watt-and-the-bistability-24-november-2026) | 5 | [doi 10.1364/OPEX.12.004742](https://doi.org/10.1364/OPEX.12.004742) | None (a lumped model) | Thermo-optic bistability and the thermal triangle |
| [Schneider 2019](#the-thermo-optic-shift-per-absorbed-watt-and-the-bistability-24-november-2026) | 5 | [doi 10.1364/OPTICA.6.000577](https://doi.org/10.1364/OPTICA.6.000577) | GaP beam; holes only as a plot; boundaries as a picture (Fig. S3) | A check of the paper: its R_th is ~3x what its geometry gives, 2x its own model's (Fig. S3) |
| [Kanellopulos 2025](#kanellopulos-et-al-microsyst-nanoeng-11-28-2025-doi-101038s41378-025-00879-6-arxiv-240603295) | 6 | [doi 10.1038/s41378-025-00879-6](https://doi.org/10.1038/s41378-025-00879-6); [arXiv 2406.03295](https://arxiv.org/abs/2406.03295) | SiN strings complete (Fig. 2 caption) but T₀; FEM τ only plotted | Slowest mode with radiating faces (exact); Eq. 3 (context) |
| [Baffou & Rigneault 2011](#baffou--rigneault-prb-84-035415-2011-doi-101103physrevb84035415) | 6 | [doi 10.1103/PhysRevB.84.035415](https://doi.org/10.1103/PhysRevB.84.035415) | Complete: every input in Table I and the text | The pulsed and CW gold sphere; Fig. 7e's Γ table (context: -36% to +18% of the exact) |
| [Hu & Hartland 2002](#hu--hartland-j-phys-chem-b-106-7029-2002-doi-101021jp020581) | 6 | [doi 10.1021/jp020581+](https://doi.org/10.1021/jp020581+) | A sphere at a uniform start, G → ∞, every constant given | Calculated τ, β (Table 1) |
| [Ekici 2008](#ekici-et-al-j-phys-d-41-185501-2008-doi-1010880022-37274118185501) | 6 | [doi 10.1088/0022-3727/41/18/185501](https://doi.org/10.1088/0022-3727/41/18/185501) | Rod and water complete; a lumped two-temperature rod; the domain's size not given | Rod against the sphere of its volume (Fig. 10) |
| [Zograf 2017](#zograf-et-al-nano-lett-17-2945-2017-doi-101021acsnanolett7b00183) | 6 | [doi 10.1021/acs.nanolett.7b00183](https://doi.org/10.1021/acs.nanolett.7b00183) | Complete but for Si and Au k | Si sphere on glass on and off its Mie resonances |
| [Fiedler 2025](#fiedler-et-al-acs-photonics-12-5668-2025-doi-101021acsphotonics5c01417-with-si) | 6 | [doi 10.1021/acsphotonics.5c01417](https://doi.org/10.1021/acsphotonics.5c01417) | Complete (SI Table S1); the contact area swept | Si sphere on a 15 nm membrane (open: 4.5 times their 670 K at 3 nm²) |
| [Setoura 2013](#setoura-et-al-acs-nano-7-7874-2013-doi-101021nn402863s-with-si) | 6 | [doi 10.1021/nn402863s](https://doi.org/10.1021/nn402863s) | k complete (SI Table S1); their model a 2-D cut | Half-embedded sphere, Eq. 1 with the mean k (exact); Table 1 (context) |
| [Barella 2021](#barella-et-al-acs-nano-15-2458-2021-doi-101021acsnano0c06185-arxiv-210810954) | 6 | [doi 10.1021/acsnano.0c06185](https://doi.org/10.1021/acsnano.0c06185); [arXiv 2108.10954](https://arxiv.org/abs/2108.10954) | ESI read 14 December | σ_abs on glass and sapphire (open, mostly explained) |
| [Rouxel 2020](#rouxel-et-al-j-phys-chem-c-124-15625-2020-doi-101021acsjpcc0c04709) | 6 | [doi 10.1021/acs.jpcc.0c04709](https://doi.org/10.1021/acs.jpcc.0c04709) | Complete but the outer and free-face conditions | Disks on sapphire, Fig. 4c, d (**gold on a substrate in time**) |
| [Panais 2023](#panais-et-al-j-phys-chem-lett-14-5343-2023-doi-101021acsjpclett3c00653) | 6 | [doi 10.1021/acs.jpclett.3c00653](https://doi.org/10.1021/acs.jpclett.3c00653) | Complete (reference case and four halvings) | Disk on a silica membrane under an 80 MHz train, Fig. 3 |
| [Panais 2024](#panais-et-al-nanoscale-16-12071-2024-doi-101039d4nr01060d) | 6 | [doi 10.1039/d4nr01060d](https://doi.org/10.1039/d4nr01060d) | Complete (as 2023, Si₃N₄ 15 and 50 nm) | Eq. 1 (exact); Fig. 3a-c |
| [Park 2012](#park-et-al-j-phys-chem-c-116-26335-2012-doi-101021jp308130d) | 6 | [doi 10.1021/jp308130d](https://doi.org/10.1021/jp308130d) | Rods by size; their model not a rod on quartz | τ of a rod on quartz in air (context) |
| [Duh 2020](#duh-et-al-nat-commun-11-4101-2020-doi-101038s41467-020-17846-6) | 6 | [doi 10.1038/s41467-020-17846-6](https://doi.org/10.1038/s41467-020-17846-6) | Blocks and constants given; domain size and boundary not | Block cooling (Fig. 4b) and CW with C_abs(T) (Fig. 3e-g), both open |
| [Tseng 2023](#tseng-et-al-arxiv-230701490-2023-not-used) | 6 | [arXiv 2307.01490](https://arxiv.org/abs/2307.01490) | In its SI, not in the arXiv file | A bistable window for the Si block (`duh2020`), once the SI is read |
| [Primo 2020](#primo-et-al-prl-125-233601-2020-doi-101103physrevlett125233601-data-zenodo-3981647) | 7 | [doi 10.1103/PhysRevLett.125.233601](https://doi.org/10.1103/PhysRevLett.125.233601) | Complete in the authors' model files: ring with an absorber (Fig. 2), split beam (Fig. 3; their saved mesh shows the holes) | **Complex g0**: g_ω and g_κ against a moving mesh (Fig. 2, the ring beside an absorber), and against their QNM theory and their frequencies over the offset (Fig. 3, the split beam) |
| [Wu 2014](#wu-et-al-prx-4-021052-2014-doi-101103physrevx4021052) | 7 | [doi 10.1103/PhysRevX.4.021052](https://doi.org/10.1103/PhysRevX.4.021052) | Through Primo's model of it | Context: measured dissipative coupling |
| [Wu, Gurioli & Lalanne 2021](#wu-gurioli-and-lalanne-acs-photonics-8-1522-2021-doi-101021acsphotonics1c00336) | 7 | [doi 10.1021/acsphotonics.1c00336](https://doi.org/10.1021/acsphotonics.1c00336) | A perspective, no geometry of its own | The complex mode volume Ṽ and the shift of a small particle (their eqs 3, 4), checked on the Mie sphere |
| [Arrangoiz-Arriola 2018](#arrangoiz-arriola-et-al-prx-8-031007-2018-doi-101103physrevx8031007) | 8 | [doi 10.1103/PhysRevX.8.031007](https://doi.org/10.1103/PhysRevX.8.031007) | Cells complete but the block's width (read off); gates and horns read off Fig. 7(b); LiNbO3 constants not given | LiNbO3 phononic-crystal cell gaps; defect modes and g to a 33 fF resonator |
| [Jiang 2019](#jiang-et-al-optica-6-845-2019-doi-101364optica6000845) | 8 | [doi 10.1364/OPTICA.6.000845](https://doi.org/10.1364/OPTICA.6.000845) | Cells and shield in the text, taper read off (a cos² fit); which face the widths are on not stated | LiNbO3 OMC: mirror-cell bands with the piezoelectric coupling, shield gap, g0 against the in-plane angle |
| [Jiang 2020](#jiang-et-al-nat-commun-11-1166-2020-doi-101038s41467-020-14863-3) | 8 | [doi 10.1038/s41467-020-14863-3](https://doi.org/10.1038/s41467-020-14863-3) | OMC as Jiang 2019; IDT only by its pitch | Mirror-cell bands at X-cut 135° |
| [Dahmani 2020](#dahmani-et-al-pr-applied-13-024069-2020-doi-101103physrevapplied13024069) | 8 | [doi 10.1103/PhysRevApplied.13.024069](https://doi.org/10.1103/PhysRevApplied.13.024069) | IDT cell (Sec. II), wall angle | IDT unit cell: f_s, f_p, k², C0 |
| [Shao 2019](#shao-et-al-optica-6-1498-2019-doi-101364optica6001498) | 8 | [doi 10.1364/OPTICA.6.001498](https://doi.org/10.1364/OPTICA.6.001498) | 2D cross-section complete; positions read off; constants not stated | Acousto-optic Δn per phonon: moving boundary, photoelastic, electro-optic (Table S1) |
| [Sarabalis 2020](#sarabalis-et-al-apl-photonics-5-086104-2020-doi-10106350012288) | 8 | [doi 10.1063/5.0012288](https://doi.org/10.1063/5.0012288) | IDT and ridge but the finger width; constants not stated (photoelastic in Table I) | k²_eff of an IDT cell against the in-plane angle |
| [Weaver 2024](#weaver-et-al-nat-nanotechnol-19-166-2024-doi-101038s41565-023-01515-y) | 8 | [doi 10.1038/s41565-023-01515-y](https://doi.org/10.1038/s41565-023-01515-y) | Table S1; cell counts and the transition read off; the sense of the 30° not given | g_om of a LiNbO3-on-Si hybrid mode (530 kHz); the block alone as a check |
| [Chiappina 2023](#chiappina-et-al-opt-express-31-22914-2023-doi-101364oe493532) | 8 | [doi 10.1364/OE.493532](https://doi.org/10.1364/OE.493532) | Captions complete; finger width, fillets and the OMC taper read off | OMC and shield cells; g_pe of the piezo box (Eq. 1's √2); the whole device |
| [Mirhosseini 2020](#mirhosseini-et-al-nature-588-599-2020-doi-101038s41586-020-3038-6) | 8 | [doi 10.1038/s41586-020-3038-6](https://doi.org/10.1038/s41586-020-3038-6) | OMC holes only (two conflicting versions); lattice taper and piezo cavity not given | OMC cells (settles the conflict); the OMC alone, loosely |
| [Stockill 2022](#stockill-et-al-nat-commun-13-6583-2022-doi-101038s41467-022-34338-x-arxiv-210704433v2) | 8 | [doi 10.1038/s41467-022-34338-x](https://doi.org/10.1038/s41467-022-34338-x); [arXiv 2107.04433](https://arxiv.org/abs/2107.04433) | GaP block read off the SEM (gap unresolved); air and substrate from a render | C_res and k²_eff of the block alone |
| [Bochmann 2013](#bochmann-et-al-nat-phys-9-712-2013-doi-101038nphys2748) | 8 | [doi 10.1038/nphys2748](https://doi.org/10.1038/nphys2748) | Beam only; electrodes inferred from C = 12 fF | Measured only: extensional modes and the static tuning, to a factor of 2 |
| [Han 2016](#han-zou--tang-prl-117-123603-2016-doi-101103physrevlett117123603) | 8 | [doi 10.1103/PhysRevLett.117.123603](https://doi.org/10.1103/PhysRevLett.117.123603) | Stack complete but the oxide; LC resonator only in part | HBAR g in the parallel-plate limits (1.9, 50 MHz) and the FSR |
| [Chu 2017](#chu-et-al-science-358-199-2017-doi-101126scienceaao1511) | 8 | [doi 10.1126/science.aao1511](https://doi.org/10.1126/science.aao1511) | Stack and disk complete; E0 a number only | HBAR g by their Eqs. S1-S4 (310 kHz, × 0.85 = 260), transverse offsets, FSR |
| [Lalanne 2019](#lalanne-et-al-josa-a-36-686-2019-doi-101364josaa36000686-arxiv-181111751) | 10 | [doi 10.1364/JOSAA.36.000686](https://doi.org/10.1364/JOSAA.36.000686); [arXiv 1811.11751](https://arxiv.org/abs/1811.11751) | Complete (three benchmarks, all codes tabulated) | The plasmonic crystal's mode (Table 2) |
| [Sauvan 2013](#sauvan-et-al-prl-110-237401-2013-doi-101103physrevlett110237401-arxiv-13048110) | 10 | [doi 10.1103/PhysRevLett.110.237401](https://doi.org/10.1103/PhysRevLett.110.237401); [arXiv 1304.8110](https://arxiv.org/abs/1304.8110) | Complete | A gold rod: mode, Ṽ, decay rate (Fig. 2); a gold sphere's pole (Table S1) |

## Data repositories

Data sets that values were read from, beside the papers they belong to. Cite both the paper and the data set when you
use them. The files in this repository compiled from the first one are listed in `NOTICE`.

| Data set | Belongs to | Licence | Used for |
| --- | --- | --- | --- |
| Primo et al. (2020), Data and simulations files for the article "Quasinormal-mode perturbation theory for dissipative and dispersive optomechanics", Zenodo, [doi 10.5281/zenodo.3981647](https://doi.org/10.5281/zenodo.3981647) (version 1.1: [4066676](https://doi.org/10.5281/zenodo.4066676)) | [Primo 2020](#primo-et-al-prl-125-233601-2020-doi-101103physrevlett125233601-data-zenodo-3981647) | CC BY 4.0 | Geometry and simulated values; three `.csv` files compiled from it |
| Primo et al. (2020), Data and simulations files for the article "Accurate modeling and characterization of photothermal forces in optomechanics", Zenodo, [doi 10.5281/zenodo.5076558](https://doi.org/10.5281/zenodo.5076558) | [Primo 2021](#primo-et-al-apl-photonics-6-086101-2021-doi-10106350055201-with-si-data-zenodo-5076558) | CC BY 4.0 | Geometry, constants and simulated values |
| Ortiz et al. (2024), Influence of thermal effects on the optomechanical coupling rate in acousto-optic cavities, Zenodo, [doi 10.5281/zenodo.10477620](https://doi.org/10.5281/zenodo.10477620) | [Ortiz 2024](#ortiz-et-al-phys-rev-a-109-023504-2024-doi-101103physreva109023504-arxiv-240104557-data-zenodo-10477620) | CC BY 4.0 | Geometry, constants and simulated values |
| Bereyhi et al. (2022), Data and code for the article "Hierarchical tensile structures with ultralow mechanical dissipation", Zenodo, [doi 10.5281/zenodo.5873961](https://doi.org/10.5281/zenodo.5873961) | Bereyhi 2022 ([Part 4](#part-4-prestressed-mechanics-stressed-silicon-nitride-and-released-films)) | CC BY 4.0 | Dimensions from the mask, simulated frequencies |
| Polyanskiy, refractiveindex.info database, [doi 10.1038/s41597-023-02898-2](https://doi.org/10.1038/s41597-023-02898-2) | each material's own paper, named in `phofo_sim/materials/optical_data.py` | CC0 1.0 | Optical constants |

Named in this file, but no value was read from them: Kersul et al. (2022), Zenodo, [doi
10.5281/zenodo.7249806](https://doi.org/10.5281/zenodo.7249806); Pottier & Bellon (2021), Zenodo, [doi
10.5281/zenodo.4703793](https://doi.org/10.5281/zenodo.4703793); Dickmann (2023), Dryad, [doi
10.5061/dryad.s7h44j1cw](https://doi.org/10.5061/dryad.s7h44j1cw).

## Part 1. Materials

Silicon: the constants the material classes use, against the papers and the group's earlier models; its thermal
constants from the measurements. GaAs and AlGaAs are with Primo 2021 ([Part
5](#part-5-photothermal-forces-heat-and-thermo-optics)). The materials of the nanoparticle and membrane cases (gold,
water, the substrates, silicon nitride) and silicon in the visible: [Materials for heat in time and
nanoparticles](#materials-for-heat-in-time-and-nanoparticles-11-december-2026).

### Silicon material parameters

#### Papers against the group's earlier models

Read from the papers and from all 66 files of the group's earlier finite-element models (nanobeams,
zippers and snowflake cavities), plus the materials of the script that built them (the group's files, unpublished).

| Source | ρ (kg/m³) | (C11, C12, C44) (GPa) | ε at 1550 nm (n) | (p11, p12, p44) |
| --- | --- | --- | --- | --- |
| Chan 2012 | — | (166, 64, 80) | not given | (−0.094, 0.017, −0.051), extrapolated to 1550 nm from data at 3.4 and 1.15 µm |
| Ren 2020 (shield only) | 2329 | (166, 64, 80) | not given | not given |
| Kersul 2023 | — | named, no values | not given | p11 = −0.094 |
| Safavi-Naeini 2010 | 2329 | isotropic, E = 170 GPa, ν not given | 11.56 (n = 3.4) | MB only |
| Hall 1967, pure Si, 25 °C | 2329.0 | (165.64, 63.94, 79.51) ± 0.02% | — | — |
| Hall 1967, pure Si, 4.2 K (≈ 0 K) | — | (167.54, 64.92, 80.24) | — | — |
| Frey 2006, 295 K / 20 K | — | — | 12.10 (3.4788) / 11.90 (3.4490) | — |
| `omc_ngs`, earlier snowflake models | 2330 | (166, 64, 80) | 12.1 | (−0.094, 0.017, −0.051) |
| Nanobeam and zipper models (2024) | 2330 | (166, 64, 80) | 12.1, with `n_indx` = 3.48 | **(−0.101, 0.0094, −0.051)** |
| The ε = 11.7 nanobeam model, offset-tether zippers, the band model | 2330 | (166, 64, 80) | **11.7** (`n_indx` = √11.7) | (−0.101, 0.0094, −0.051) where defined |
| `NbGeomKersulEqs` | 2330 | (166, 64, 80) | 12.1 in the material, **but `n_indx` = √11.7 in the g0 expressions** | (−0.101, 0.0094, −0.051) |
| Other zipper models | 2330 and 2329 | (166, 64, 80), plus an isotropic E = 170 GPa, ν = 0.28 set | 11.7 and n = 3.48 | (−0.094, 0.017, −0.051) |
| `ZipperLossRateSurfInt` | 2330 | (166, 64, 80) | 12.11 | — |

Findings:
- **Stiffness and density agree everywhere.** (166, 64, 80) GPa is Hall's room-temperature (165.64, 63.94, 79.51)
  rounded; E⟨100⟩ differs by 0.3% (130.4 vs 130.0 GPa).
- **ε = 11.7 is wrong for 1550 nm.** It is silicon's static permittivity. At 1550 nm, Frey gives ε = 12.10 at 295 K
  and 11.90 at 20 K; 11.7 matches neither. In a model with ε = 11.7 the optical modes come out about 1.7% high in
  frequency (√(12.1/11.7) [derived]). This affects the earlier band model used as a cross-check for Chan 2012.
- **`NbGeomKersulEqs` is internally inconsistent.** The eigenproblem uses ε = 12.1, but the g0 expressions use
  `n_indx` = √11.7. The photoelastic term scales as n⁴ and the moving-boundary term contains (n² − 1), so g0
  there is off by a few % [derived].
- **Its optical mode is at 193.41 THz** (ε = 12.1), the title of a result plot saved in the file. The
  Kersul-equation g0 uses that solved frequency. Its "Old equations" table instead multiplies by 196.46 THz,
  the optical frequency of the group's ε = 11.7 model, so that table's g0 is 1.6% too large in magnitude
  [derived] (VALIDATION.md, Chan 2012 cavity: modes and g0).
- **Two photoelastic sets are in use.** The snowflake models and the other zipper models use Chan 2012's
  (−0.094, 0.017, −0.051). The nanobeam and offset-tether zipper models use (−0.101, 0.0094, −0.051), which has
  p12 about half as large. The models do not record the source of the second set. Chan 2012 attributes its
  sim-to-measurement g0 gap to uncertain photoelastic constants, so the choice matters. The two sets turn out to be
  Biegelsen's 3.39 µm (1974) and 1.152 µm (1975) measurements; see
  [Photoelastic constants: independent sources](#photoelastic-constants-independent-sources)
  below.

#### Temperature dependence

**Refractive index: Frey et al., Proc. SPIE 6273 (Optomechanical Technologies for Astronomy), 790–799 (2006), [doi
10.1117/12.672850](https://doi.org/10.1117/12.672850).** Absolute index measured from 20 to 300 K and 1.1 to 5.6 µm
(±1×10⁻⁴). Three-term Sellmeier model with 4th-order polynomials in T (Table 5): n²(λ, T) − 1 = Σᵢ Sᵢ(T) λ² / (λ² −
λᵢ(T)²), with Sᵢ(T) = Σⱼ Sᵢⱼ Tʲ and λᵢ(T) = Σⱼ λᵢⱼ Tʲ.

| Term | S1 | S2 | S3 | λ1 (µm) | λ2 (µm) | λ3 (µm) |
| --- | --- | --- | --- | --- | --- | --- |
| T⁰ | 10.4907 | −1346.61 | 4.42827E+07 | 0.299713 | −3.51710E+03 | 1.71400E+06 |
| T¹ | −2.08020E−04 | 29.1664 | −1.76213E+06 | −1.14234E−05 | 42.3892 | −1.44984E+05 |
| T² | 4.21694E−06 | −0.278724 | −7.61575E+04 | 1.67134E−07 | −0.357957 | −6.90744E+03 |
| T³ | −5.82298E−09 | 1.05939E−03 | 678.414 | −2.51049E−10 | 1.17504E−03 | −39.3699 |
| T⁴ | 3.44688E−12 | −1.35089E−06 | 103.243 | 2.32484E−14 | −1.13212E−06 | 23.5770 |

- The pdftotext layout of this table is scrambled. The values above were reassembled and verified against Frey's
  Table 2: n(1.5 µm) at 30, 100, 200 and 295 K, n(1.1 µm, 295 K) and n(3.0 µm, 150 K) are reproduced to 1×10⁻⁵.
- At 1550 nm: n = 3.4788 (295 K), 3.4633 (200 K), 3.4519 (100 K), 3.4489 (30 K), 3.4490 (20 K).
  dn/dT = 1.76×10⁻⁴ K⁻¹ at 295 K.
- Between 295 K and the cryostat, n drops by 0.030 (0.86%). Optical modes move up by about the same fraction, about
  1.7 THz at 194 THz [derived], more than phofo_sim's agreement with that model (0.1%).

**Thermo-optic coefficient below 40 K: Komma et al., APL 101, 041905 (2012), [doi
10.1063/1.4738989](https://doi.org/10.1063/1.4738989).**
- dn/dT at 1550 nm from 5 to 300 K, only as plotted data (Fig. 4): 1.8×10⁻⁴ K⁻¹ at 300 K, falling to 10⁻⁸ K⁻¹ at
  5 K (± 2×10⁻⁸). No fit formula.
- It agrees with Frey above 30 K (its ref. 11, which it also uses for the absolute n); α in its evaluation is
  Lyon 1977.
- The eight points of the inset of Fig. 4, read from the vector drawing of the figure in the PDF (7 December
  2026), in K⁻¹ at 5, 10, ... 40 K: 9.99×10⁻⁹, 8.32×10⁻⁸, 4.65×10⁻⁷, 1.53×10⁻⁶, 2.97×10⁻⁶, 7.03×10⁻⁶, 1.046×10⁻⁵,
  1.557×10⁻⁵ [read from the figure]. The same points in Fig. 5 agree to 2%. Against the slope of the Frey fit
  as `silicon.py` has it: 0.998 at 40 K, 1.09 at 35 K, 2.0 at 30 K (the slope of the fit is negative between 20
  and 28 K, at the lower end of its range); the points of Fig. 5 are 0.82 of that slope at 52 and 60 K, 0.91 from
  60 to 100 K (median), 0.99 from 100 to 200 K and 1.05 above.
- Use: `silicon_dn_dT` below 40 K, log-log between the points, scaled to meet the Frey slope at 40 K; the value at
  5 K below that.
- Use: the index below 40 K is Frey's value at 40 K less the integral of these points (`silicon_refractive_index`),
  so that n and dn/dT agree. At 1550 nm that is 3.44893 at 30 K and 3.44889 at 20 K, where Frey's fit has 3.44894
  and 3.44896 (his table: 3.4489 and 3.4490): 7×10⁻⁵ lower at 20 K, inside the ±1×10⁻⁴ of his absolute index. Below
  20 K n falls by 6×10⁻⁶ more [the integral of the points]; it was held at Frey's value at 20 K before 7 December
  2026.
- The Frey fit with the coefficients above has a pole at 21.384 K: λ₃(T) passes through zero there (-1654 µm at
  21.38 K, +285 000 µm at 22 K), and within 0.01 K of it n is off by up to 0.3 at 1.55 µm [found by a scan of n(T)
  in steps of 0.002 K, 7 December 2026]. From 40 K up the fit is smooth. The index does not use the fit below 40 K.
- Above 300 K the fit cannot be continued either: λ₂(T) passes the wavelength, at 319.0 K and at 601.4 K for
  1.55 µm. There the slope of the fit is 1.83×10⁻⁴ K⁻¹ at 310 K, 2.4×10⁻⁴ at 315 K, 8×10⁻³ at 318 K and −1×10⁻² at
  320 K, and n is 4.04 at 600 K [scan of the fit, 7 December 2026]. The index does not use the fit above 300 K.

**Refractive index above 300 K: Li, J. Phys. Chem. Ref. Data 9, 561 (1980), [doi
10.1063/1.555624](https://doi.org/10.1063/1.555624).**
- Recommended values for silicon from 1.2 to 14 µm and 100 to 750 K, from one equation fitted to the measurements
  (his eq. 22), read from the pages of the NIST reprint on 8 December 2026 (the text layer of the scan is not
  usable):
  n²(λ, T) = ε(T) + L(T)/λ² (A₀ + A₁T + A₂T²), with ε(T) = 11.4445 + 2.7739×10⁻⁴ T + 1.7050×10⁻⁶ T² −
  8.1347×10⁻¹⁰ T³, A₀ = 0.8948, A₁ = 4.3977×10⁻⁴, A₂ = 7.3835×10⁻⁸ (λ in µm), L(T) = exp(−3 ΔL(T)/L₂₉₃) and, for 293
  to 1600 K, ΔL/L₂₉₃ = −0.071 + 1.887×10⁻⁶ T + 1.934×10⁻⁹ T² − 4.544×10⁻¹³ T³ as printed.
- The constant −0.071 is in percent: with −0.071×10⁻² the expansion is zero at 293 K (−3×10⁻⁶) and the equation
  gives his Table 1; as printed it gives n = 3.4953 at 1.5 µm and 293 K, where the table has 3.4799 [derived].
- Table 1, n at 293, 350, 400, 450, 500, 550, 600, 650, 700, 750 K: at 1.50 µm 3.4799, (350 K not readable in the
  scan), 3.5010, 3.5117, 3.5228, 3.5343, 3.5460, 3.5578, 3.5697, 3.5816; at 1.55 µm 3.4757, 3.4865, 3.4966, 3.5072,
  3.5183, 3.5297, 3.5413, 3.5530, 3.5648, 3.5766. Table 2, dn/dT in 10⁻⁴ K⁻¹ at the same temperatures: at 1.50 µm
  1.835, 1.984, 2.095, 2.188, 2.262, 2.319, 2.357, 2.379, 2.383, 2.370; at 1.55 µm 1.818, 1.967, 2.078, 2.171,
  2.245, 2.302, 2.340, 2.361, 2.365, 2.352. The equation as `silicon.py` has it gives these to 1.2×10⁻⁴ in n and
  0.002×10⁻⁴ K⁻¹ in dn/dT. His dn/dT is largest at 700 K and falls above: the cubic ε(T), not silicon.
- Uncertainties as he gives them: ±2×10⁻³ in n, ±0.15×10⁻⁴ K⁻¹ in dn/dT (8% at 300 K).
- Against the Frey fit at 300 K: n is 2.7×10⁻³ lower at 1.55 µm (3.47697 for 3.47967), 5.4×10⁻³ at 1.2 µm and
  3.1×10⁻³ at 5.6 µm. The slope is 1.838×10⁻⁴ K⁻¹ for Frey's 1.776×10⁻⁴ at 1.55 µm: Frey's is 0.966 of Li's there,
  0.935 at 1.2 µm, 0.946 at 1.31 µm, 0.990 at 2 µm and 1.023 at 5.6 µm [derived]. Komma's points are 1.05 of the
  Frey slope above 200 K (above), and the polynomial in the script of Ortiz 2024 ([Part
  5](#part-5-photothermal-forces-heat-and-thermo-optics)) has 1.880×10⁻⁴ at 300 K, 2.122×10⁻⁴ at 400 K and 2.429×10⁻⁴ at
  550 K, where Li has 1.838, 2.078 and 2.302. So the Frey slope at 300 K is the lowest of the four, by 3 to 6%.
- Use: above 300 K, n(λ, T) = n_Frey(λ, 300 K) + s(λ) [n_Li(λ, T) − n_Li(λ, 300 K)] and dn/dT = s(λ) dn_Li/dT, with
  s the ratio of the Frey slope to Li's at 300 K, so that n and dn/dT are continuous at 300 K and n is the integral
  of dn/dT. At 1.55 µm: dn/dT 1.776×10⁻⁴ at 300 K, 2.008×10⁻⁴ at 400 K, 2.262×10⁻⁴ at 600 K; n 3.47967, 3.49865,
  3.54182. That is 3.4% below Li's dn/dT at every temperature, inside his ±8%. Above 750 K the slope at 750 K is
  kept, with a warning.

**Elastic constants, 4–310 K: Hall, Phys. Rev. 161, 756 (1967), [doi
10.1103/PhysRev.161.756](https://doi.org/10.1103/PhysRev.161.756).**

Method and samples (Sec. II):
- Pulse-echo ultrasound (12–60 MHz), so these are adiabatic moduli. Velocities are given to ±0.01% (Table I).
- Data away from 25 °C are corrected for thermal expansion with Gibbons, [Phys. Rev. 112, 136
  (1958)](https://doi.org/10.1103/PhysRev.112.136) and Carr et al., [Phil. Mag. 12, 157
  (1965)](https://doi.org/10.1080/14786436508224956).
- "Pure": n-type, 150 Ω·cm, density 2.3290 ± 0.0002 g/cm³ at 25 °C.
- "Doped": phosphorus, 3.26 mΩ·cm, 1.98×10¹⁹ cm⁻³, density 2.3297 g/cm³.
- Cubes of about 1.5 cm, faces within 0.1° of (100), (011), (01̄1).

Tables (10¹² dyn/cm² = 100 GPa, given here in GPa, ±0.02%):

| | C11 | C12 | C44 | Source |
| --- | --- | --- | --- | --- |
| Pure, 25 °C | 165.64 | 63.94 | 79.51 | Tables III, IV |
| Pure, 25 °C, McSkimin & Andreatch, [J. Appl. Phys. 35, 3312 (1964)](https://doi.org/10.1063/1.1713214) | 165.63 | 63.87 | 79.55 | Table III |
| Pure, 4.2 K ("may be taken as the elastic moduli at 0 K") | 167.54 | 64.92 | 80.24 | Table V |
| Doped, 25 °C | 163.94 | 64.77 | 79.19 | Table IV |
| Doped, 4.2 K | 163.82 | 66.84 | 79.97 | Table V |

Pure silicon between 4.2 and 310 K, read from Figs. 1–3, which plot C11, C′ = ½(C11 − C12) and C44 [fig: ±0.1 GPa
for C11 and C′, ±0.05 GPa for C44; C12 = C11 − 2C′ is ±0.2 GPa]. The 4.2 and 298 K rows are the table values:

| T (K) | C11 | C′ | C44 | C12 [derived] |
| --- | --- | --- | --- | --- |
| 4.2 | 167.54 | 51.31 | 80.24 | 64.92 |
| 50 | 167.54 | 51.31 | 80.24 | 64.92 |
| 100 | 167.38 | 51.31 | 80.19 | 64.76 |
| 150 | 167.21 | 51.25 | 80.10 | 64.71 |
| 200 | 166.74 | 51.15 | 79.96 | 64.44 |
| 250 | 166.23 | 51.05 | 79.78 | 64.13 |
| 298 | 165.64 | 50.85 | 79.51 | 63.94 |

- All three are flat to within the reading below about 70–80 K, then fall almost linearly.
- Wachtman fits c(T) = c0 − B·T·exp(−T0/T) to these points [derived]. Each reproduces the points to ≤ 0.03 GPa rms
  and the 4.2 K and 298 K table values to 0.02 GPa. They are valid for 0–310 K only:

  | Constant | c0 (GPa) | B (GPa/K) | T0 (K) | rms (GPa) |
  | --- | --- | --- | --- | --- |
  | C11 | 167.54 | 0.01670 | 288 | 0.029 |
  | C′ | 51.31 | 0.00670 | 444 | 0.012 |
  | C44 | 80.24 | 0.00700 | 320 | 0.016 |

  C12(T) = C11(T) − 2C′(T).
- From 298 K to 4 K: C11 +1.15%, C12 +1.53%, C44 +0.92%; E⟨100⟩, E⟨110⟩ and E⟨111⟩ all rise about 1.0%
  [derived]. Mechanical frequencies therefore rise by about 0.5% on cooling, about 50 MHz at 10 GHz [derived].
- **Doping matters at the 1–2% level.** At 1.98×10¹⁹ cm⁻³ P, C11 is 1.0% lower at 25 °C and 2.2% lower at 4.2 K,
  C12 up to 3% higher, C44 0.4% lower. The doped constants also change with temperature differently: C11 has a
  maximum near 160 K and C′ rises on heating (Figs. 1, 2). For the usual lightly doped device layers the pure
  values apply.
- Room-temperature Young's moduli from Hall's 25 °C constants [derived]: E⟨100⟩ = 130.0, E⟨110⟩ = 169.0,
  E⟨111⟩ = 187.7 GPa. The isotropic E = 170 GPa of Safavi-Naeini 2010 and the other zipper models is therefore close to
  E⟨110⟩, and 30% too stiff for strain along ⟨100⟩. An isotropic model only stands in for anisotropic silicon in
  benchmarks that used one.

**Young's modulus above room temperature: Vanhellemont et al., ECS Trans. 64 (11), 283 (2014), doi
10.1149/06411.0283ecst.**
- Samples: Czochralski Si, 0.01–10 Ω·cm, bars measured in flexure by impulse excitation (IET), from room
  temperature to the melting point.

**Young's modulus above room temperature: Vanhellemont et al., ECS Trans. 64 (11), 283 (2014), doi
10.1149/06411.0283ecst.**
- Wachtman's equation E⟨ijk⟩(T) = E0 − B·T·exp(−T0/T), fitted between **100 and 900 °C** (Table II, averages):

  | Direction | E0 (GPa) | B (GPa/K) | T0 (K) |
  | --- | --- | --- | --- |
  | ⟨100⟩ | 127.4 ± 1.5 | 0.01393 | 703.7 |
  | ⟨110⟩ | 161.52 ± 0.33 | 0.01628 | 663.7 |
  | ⟨111⟩ | 182.2 ± 1.4 | 0.01762 | 631 |

- Table II also lists E⟨ijk⟩ at 298 K from its ref. 22: undoped 130.0, 169.0 and 187.7 GPa (⟨100⟩, ⟨110⟩,
  ⟨111⟩), matching Hall [derived]. With 2.9×10¹⁹ cm⁻³ P: 127.3, 167.4 and 187.1 GPa.
- Eqs. 4–6 convert E⟨100⟩, E⟨110⟩ and E⟨111⟩ to c11, c12, c44 through the Keating relation
  2c44(c11 + c12) = (c11 − c12)(c11 + 3c12), and to compliances. The resulting c_ij(T) "will be published elsewhere";
  they are not in this paper.
- Above 0.6 T_m (about 900 °C) E falls faster than the fit.
- **Not suited below room temperature.** Extrapolated to our range, the fit gives only +0.3% stiffening from 298 to
  4 K, a third of Hall's +1.0%. Its absolute E⟨100⟩ at 298 K, 127.0 GPa, is 2.3% below Hall's 130.0 GPa; its
  per-sample E0 values scatter by 2%.
- Use it only for heating above room temperature (photothermal or annealing questions), and anchor it to Hall at
  room temperature.

#### Photoelastic constants: independent sources

What each kind of measurement determines matters here:
- **Birefringence** (piezo-birefringence, polariscopes, polarimetry) sees only the shear-like combinations, p11 − p12
  and p44.
- **The hydrostatic part p11 + 2p12** needs an acousto-optic measurement (Bragg diffraction efficiency) or the
  pressure dependence of n.
- g_PE of a breathing mode depends on all three components.

**Primary sources read in full or in the relevant part**

| Source | Method, sample | λ | p11 | p12 | p44 | p11 − p12 | p11 + 2p12 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Biegelsen, [PRL 32, 1196 (1974)](https://doi.org/10.1103/PhysRevLett.32.1196), Table I (in Zotero) | Acousto-optic Bragg diffraction against fused silica, 225 MHz; p-type 54 Ω·cm cubes; signs from photoelastic refraction | 3.39 µm (0.37 eV) | −0.094 ± 0.005 | +0.017 ± 0.001 | −0.051 ± 0.002 | −0.111 | −0.059 ± 0.003 (his p̄) |
| Biegelsen, [PRB 12, 2427 (1975)](https://doi.org/10.1103/PhysRevB.12.2427), Table I (in Zotero) | Same acousto-optic method, 280 MHz, simultaneous 3.391 and 1.152 µm beams; measures the ratio ξ = q(1.152)/q(3.391) | 1.152 µm (1.08 eV) | −0.101 ± 0.007 | +0.0093 ± 0.0006 | not measured | −0.110 | −0.082 |
| Biegelsen 1975, Eq. 3, evaluated at 1550 nm (0.800 eV) [derived] | q(E) = α0 + (α1/E0²)E² fitted to both wavelengths | 1550 nm | −0.098 ± 0.004 | +0.0132 ± 0.0008 | — | −0.111 | −0.071 ± 0.005 |
| Dickmann et al., [Sci. Rep. 13, 19455 (2023)](https://doi.org/10.1038/s41598-023-46819-0) (in Zotero) | Polarimetric stress birefringence, 10×10×15 mm cubes, (100) and (110), 5–300 K | 1550 nm | — | — | −0.050 [derived, fig] | −0.119 ± 0.002 [derived] | not measurable |

Biegelsen 1975:
- He reports q = −ε²p, so that Δε = q S:
  - 3.391 µm: q1111 = +13.0 ± 0.6, q1122 = −2.41 ± 0.1, ε = 11.758
  - 1.152 µm: q1111 = +15.7 ± 1.1, q1122 = −1.45 ± 0.1, ε = 12.468
  - ε comes from Salzberg & Villa.
- The p values above are −q/ε² [derived]; at 3.39 µm they give back the 1974 set.
- **Eq. 3, the dispersion:** q(E) = α0 + (α1/E0²)E², with E in eV:
  - q1111: α0 = 12.6 ± 0.6, α1/E0² = 2.63 ± 0.3
  - q1122: α0 = −2.54 ± 0.1, α1/E0² = 0.94 ± 0.09
  - It reproduces the table at both wavelengths to 0.05 [derived].
  - At 1550 nm it gives q1111 = 14.28 and q1122 = −1.94, converted with ε = 12.10 (Frey, 295 K).
  - Valid below the indirect edge, (E/E0)² ≲ 0.08.
- p44 (q1212) was measured only at 3.39 µm (1974). No dispersion is given for it.
- He compares the dispersion of p11 − p12 with piezo-birefringence: Higginbotham, Cardona & Pollak find +6% from 1.4
  to 1.1 µm and +10% from 2.02 to 1.1 µm, matching his data. Nikitenko & Martynenko find −10%, which he discounts.
- **For g0 the relevant quantity is q = −ε²p** (δε = q S). A p set derived with one ε and used with another ε is
  silently rescaled by the ratio of the ε². `phofo_sim` should store q, or p together with the ε it belongs to.

Dickmann 2023:
- Their p11 − p12 = −0.126 and p44 = −0.053 (written Γ) are the room-temperature values of their Kramers–Kronig-type
  fit. Through their Eq. 7, Δn = (n³/2) Γ C⁻¹ σ with (c11, c12, c44) = (165.7, 63.9, 79.6) GPa, these give the
  quoted −2.617 (100) and −1.378×10⁻¹¹ Pa⁻¹ (110).
- **The direct measurement at 293 K is Δn/Δσ = (−2.463 ± 0.034)×10⁻¹¹ Pa⁻¹ for (100).** Through the same Eq. 7 with
  n = 3.48, that is p11 − p12 = −0.119 ± 0.002 [derived], 7% above Biegelsen's −0.111 in magnitude, not 14%.
- The (110) value, about −1.33×10⁻¹¹ Pa⁻¹ at 300 K [fig], gives p44 ≈ −0.050 [derived]. That takes (110) to measure
  p44/c44 alone, as their model does.
- Their own comparison: "small deviations" in p11 − p12, p44 "in very good agreement".
- **Temperature (Fig. 5):** both orientations grow by about 45% in magnitude from 300 to 5 K [fig]. (100) goes from
  about −2.45 to −3.55, and (110) from about −1.33 to −1.93 ×10⁻¹¹ Pa⁻¹; the abstract says about 40%. Most of the
  change happens between 80 and 300 K.
  - Converted with n(20 K) = 3.449 (Frey) and Hall's 4 K stiffness: **p11 − p12 ≈ −0.18 and p44 ≈ −0.075 at 5 K**
    [derived, fig].
- Data and fits at 1 K steps, 0–300 K, are on Dryad ([doi
  10.5061/dryad.s7h44j1cw](https://doi.org/10.5061/dryad.s7h44j1cw)); the files need a Dryad login. The fit parameters
  are in their supplementary Appendix C, which is not in Zotero.

**Values used by the papers and the group**

| Set | Used by | Source as stated | p11 | p12 | p44 | p11 − p12 | p11 + 2p12 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | Chan 2012, `omc_ngs`, the earlier snowflake and the other zipper models | Chan: "extrapolated from data at 3.4 µm and 1.15 µm" (Biegelsen 1974 and 1975) | −0.094 | 0.017 | −0.051 | −0.111 | −0.060 |
| B | The earlier nanobeam and offset-tether zipper models | not recorded in the models | −0.101 | 0.0094 | −0.051 | −0.110 | −0.082 |

- **Set A is Biegelsen's 3.39 µm measurement, digit for digit.** Chan's text calls it extrapolated from 3.4 and
  1.15 µm data, but an extrapolation to 1550 nm gives p11 = −0.098, p12 = +0.013 (Biegelsen's own Eq. 3).
- **Set B is Biegelsen's 1.152 µm measurement (1975, Table I)** for p11 and p12, verified. Its p44 is the 3.39 µm
  value carried over; p44 was not measured at 1.15 µm.
- **The two sets differ only in the hydrostatic part** (−0.060 vs −0.082). p11 − p12 and p44 are the same. So
  birefringence data, Dickmann's included, cannot decide between them.
- **Neither is the 1550 nm value.** 1550 nm lies between the two wavelengths, and set B is the further from it. At
  1550 nm, Biegelsen's fit gives a hydrostatic part of −0.071.

**Piezo-optic (stress) determinations, near-infrared polariscopes**

As tabulated by Stoehr et al., J. Sens. Sens. Syst. 9, 209 (2020), [doi
10.5194/jsss-9-209-2020](https://doi.org/10.5194/jsss-9-209-2020), Table 1, in 10⁻¹³ Pa⁻¹, with signs as each author
reports them. The conversion to p uses Hall's 25 °C stiffness, |p11 − p12| =
|π11 − π12|(c11 − c12) and |p44| = |π44| c44 [derived]. Authors differ in a factor 2 in the π44 convention; the
conversion assumes none. The wavelength of each study (near-infrared, around 1.1–1.3 µm) was not checked.

| Study | π11 − π12 | π44 | \|p11 − p12\| | \|p44\| |
| --- | --- | --- | --- | --- |
| Stoehr 2020 (Brazilian disc, grey-field polariscope) | 14.4 | 9.4 | 0.146 | 0.075 |
| Liang et al. 1992 | −12.2 | 6.5 | 0.124 | 0.052 |
| He et al. 2004 | 9.9 | 6.5 | 0.101 | 0.052 |
| Zheng & Danyluk 2002 | −12.2 | −6.5 | 0.124 | 0.052 |
| Giardini 1958 | −14.4 | −5.0 | 0.146 | 0.040 |
| For comparison: Biegelsen, set A | −10.9 [derived] | −6.4 [derived] | 0.111 | 0.051 |

**Older values quoted by Biegelsen (1974, p. 1197–1198)**
- Pedinoff & Seguin, acoustic, ±40%: |p11| = 0.08, |p12| = 0.01, |p44| = 0.07.
- Piezo-birefringence of Nikitenko & Martynenko extrapolated to 3.39 µm: p11 − p12 = −0.154, p44 = −0.077.
- A "more sophisticated" piezo-birefringence measurement: p11 − p12 = −0.118, p44 = −0.048.
- Hydrostatic part from dn/dP: −0.150 (one study), −0.070 (Vetter, static).

**Theory.** Hounsome et al., phys. stat. sol. (a) 203, 3088 (2006), [doi
10.1002/pssa.200671121](https://doi.org/10.1002/pssa.200671121), compute p11 + 2p12, p12 − 2p11 and p44 by DFT and
report "good agreement" with experiment, including the frequency dependence. The full text and numbers were not
accessible.

**Summary for 1550 nm**

| Component | Room temperature | Basis | 5 K |
| --- | --- | --- | --- |
| p44 | −0.051 (−0.050 to −0.053) | Biegelsen at 3.39 µm; Dickmann at 1550 nm; three birefringence studies | ≈ −0.075 [derived, fig] |
| p11 − p12 | −0.111 to −0.119 | Biegelsen Eq. 3 (−0.111); Dickmann measured (−0.119 ± 0.002) | ≈ −0.18 [derived, fig] |
| p11 + 2p12 | −0.071 ± 0.005 | Biegelsen Eq. 3 at 0.80 eV | no data |

Two room-temperature sets for the package [derived]:
- **"biegelsen1975_1550"**: Biegelsen's Eq. 3 at 1550 nm, with p44 from 1974:
  p11 = −0.098, p12 = +0.013, p44 = −0.051. One consistent experiment.
- **"1550_combined"**: Dickmann's measured p11 − p12 with Biegelsen's hydrostatic part at 1550 nm:
  p11 = −0.103, p12 = +0.016, p44 = −0.050.

The two differ by 5% in p11 and 20% in p12. Sets A and B bracket them on the hydrostatic part.

**Cryogenic.**
- The shear combinations grow by about 45–50% to 5 K (Dickmann). The hydrostatic part has no low-temperature data.
- Room-temperature constants therefore likely underestimate g_PE of devices measured at mK. By how much depends on
  the hydrostatic part, which nobody has measured cold.
- A sensitivity run on Chan 2012 would show the effect: sets A, B, the two 1550 nm sets, and the 5 K shear values
  with the hydrostatic part held at its room-temperature value.

**Not covered by these papers.**
- Thermal contraction of the geometry, and the density change that follows from it. Both are of order 10⁻⁴ from
  300 K to 4 K, below the other effects. Hall's own expansion sources (Gibbons 1958, Carr et al. 1965) are the
  candidates; neither is in the Zotero library yet.
- Isotropic Poisson ratio: no paper here gives one for silicon. The other zipper models use ν = 0.28, and Vanhellemont uses
  ν = 0.22 in a side remark. Anisotropic C_ij make it unnecessary except for the isotropic benchmarks.

### Silicon thermal constants: the measurements (24 November 2026)

`silicon_thermal(T)` in `materials/silicon.py` takes each constant from a measurement, as a function of T, instead
of a named set copied from one paper's model. The sources were read from the PDFs in Zotero; the checks are in
`tests/test_materials.py`.

| Constant | Source | Range | Check |
| --- | --- | --- | --- |
| c_p | Desai, [J. Phys. Chem. Ref. Data 15, 967 (1986)](https://doi.org/10.1063/1.555761), Table 4 (J/(mol K)), log-log interpolation; molar mass 28.0855 g/mol | 1-300 K | 20.007 at 298.15 K, 0.481 at 30 K (17.126 J/(kg K)) |
| c_p above 300 K | the same paper, Table 5 (the solid, every 50 K to 1000 K, every 100 K to the melting point at 1687 K), read from the page of the NIST reprint on 7 December 2026; it has Table 4's values at 298.15 and 300 K | 300-1687 K | 21.324 at 350 K, 22.258 at 400 K (792.5 J/(kg K)), 26.569 at 1000 K, 28.930 at 1687 K |
| α | Middelmann, Walkov, Bartl & Schödel, [PRB 92, 174113 (2015)](https://doi.org/10.1103/PhysRevB.92.174113): Eq. (4) with Table I (sample 2), three Einstein terms; the default from 18 K. Below 18 K the default is Lyon 1977: Middelmann's uncertainty is larger than α there (Table II: -2.0 ± 1.7 at 18.15 K, -0.1 ± 3.0 at 13.15 K, 0.0 ± 11.2 at 8.15 K, in 1e-9 1/K), and the fit stays negative down to 0 K where Lyon has α > 0 below 17.8 K | 7-293.15 K (used from 18 K) | Table II to 1e-9 1/K (-40.9 at 28.15 K, 2556.1 at 293.15 K) |
| α | Lyon, Salinger, Swenson & White, [J. Appl. Phys. 48, 865 (1977)](https://doi.org/10.1063/1.323747), Table II, linear interpolation; 4.8e-13 T³ below 14 K | 4-340 K | the table itself (-5.29e-8 at 30 K) |
| α above 340 K | Okada & Tokumaru, [J. Appl. Phys. 56, 314 (1984)](https://doi.org/10.1063/1.333965), their empirical formula, measured crystals within ±2e-7 1/K of it; 4.1e-8 below Lyon at 340 K, which is added so that α is continuous there | 340-1500 K | 4.258e-6 at 1000 K from the formula (4.299e-6 with the join) |
| dn/dT | the T-slope of Frey 2006 (the index fit already in `silicon.py`); Komma et al., [APL 101, 041905 (2012)](https://doi.org/10.1063/1.4738989) agree from 30 to 300 K at 1550 nm; used from 40 K | 40-300 K | 1.765e-4 at 295 K |
| dn/dT above 300 K | the T-slope of the fit of Li, [J. Phys. Chem. Ref. Data 9, 561 (1980)](https://doi.org/10.1063/1.555624), eq. (22), times the ratio of the Frey slope to it at 300 K (0.966 at 1.55 µm) so that dn/dT is continuous there; n above 300 K is its integral | 300-750 K, from 1.2 µm | Li's Table 2 at 1.55 µm: 2.078e-4 at 400 K, 2.340e-4 at 600 K; with the join 2.008e-4 and 2.262e-4 |
| dn/dT below 40 K | Komma et al., [APL 101, 041905 (2012)](https://doi.org/10.1063/1.4738989), the points of the inset of Fig. 4 at 1550 nm, log-log interpolation, scaled to the Frey slope at 40 K (by 0.999 at 1550 nm); the value at 5 K below 5 K | 5-40 K | 1e-8 at 5 K, 7.02e-6 at 30 K |
| k, bulk | Glassbrenner & Slack, [Phys. Rev. 134, A1058 (1964)](https://doi.org/10.1103/PhysRev.134.A1058), Table I: smoothed values, high-purity single crystals, ±5%, log-log interpolation | 50-1681 K | 156 W/(m K) at 300 K, 159 at 295 K |
| k, bulk below 50 K | the "standard curve" for natural Si of Touloukian et al., TPRC Data Series vol. 1 (1970), the + symbols of Fig. 4 in Sparavigna, hal-01626126 (2017) (data of Ruf et al., [Solid State Commun. 115, 243 (2000)](https://doi.org/10.1016/S0038-1098%2800%2900172-1)), digitized by C. Kersul. Glassbrenner & Slack leave this range out: there k depends on the sample's size | 3-50 K | its last point (2649 at 50.22 K) is 2.4% above Glassbrenner & Slack there: the curve is used to its point at 45.51 K and joined to their 2600 at 50 K, so k is continuous (a step of 2.5% before 8 December 2026); at 30 K it changes the zipper's k by 0.5% (Matthiessen) |
| k, bulk below 3 K | Ho, Powell & Liley, [J. Phys. Chem. Ref. Data 1, 279 (1972)](https://doi.org/10.1063/1.3253100), p. 394: the table TPRC printed of its curve for high-purity Si ("merely typical values" below 300 K), its two lowest entries, 0.454 W/(cm K) at 2 K and 0.0693 at 1 K (marked extrapolated). The digitized points of the row above lie below this table: 28% at 3 K, 13% at 10 K, 2-4% from 18 K up; the two are joined as they are. The + symbols of Sparavigna's Fig. 4, measured again, are the digitized points to the 5% they can be read to, at this table's temperatures and with its values from 18 to 90 K: the curve Ruf plotted has lower values below 18 K (probably the 1970 edition of the table), and the figure, which stops at 0.7 W/(cm K), shows nothing below 3 K | 1-3 K | 45.4 W/(m K) at 2 K, 6.93 at 1 K |
| k, nanostructure | Matthiessen: 1/k = 1/k_bulk + 1/k_B, k_B = ρ c_p v Λ / 3, Λ = 1.12 √(w d) (Casimir, [Physica 5, 495 (1938)](https://doi.org/10.1016/S0031-8914%2838%2980162-2)), v = 5718 m/s, the Debye average of Hauer et al., [PRA 99, 053803 (2019)](https://doi.org/10.1103/PhysRevA.99.053803): 9148, 4679, 5857 m/s | any T | 23.01 W/(m K) for the zipper at 30 K |

**The boundary term is an upper bound above about 10 K (8 December 2026).** k_B = ρ c_p v Λ / 3 is gray: all of
the heat capacity moves at the speed of sound over one length Λ.
- That is Casimir's limit only where c_p follows Debye's T³. Desai's table has 7.740×10⁻⁶ T³ J/(mol K) to 10 K;
  at 30 K it has 0.481, 2.3 times that T³ (0.209) [derived], and at 50 K 2.3 times too. The rest of the heat
  capacity is in phonons slower than sound, which k_B counts at 5718 m/s.
- Near room temperature Matthiessen's rule with this k_B takes too little off the bulk value. At 295 K the bulk
  k is that of one mean free path 3 k / (ρ c_p v) = 50 nm [derived], so the zipper's beam (Λ = 304 nm) keeps 86%
  of the bulk k: 136.5 of 159.2 W/(m K). Ju & Goodson, [Appl. Phys. Lett. 74, 3005
  (1999)](https://doi.org/10.1063/1.123994) (read on 8 December 2026, [the next
  section](#silicon-thermal-conductivity-of-films-and-wires-8-december-2026)): the phonons that carry the heat at room
  temperature have an effective mean free path near 300 nm, "much longer than the value of 43 nm predicted when phonon
  dispersion is neglected", and scattering at the faces lowers k by up to 50% in films of order 100 nm.
- The share of the bulk value that is left, by this rule, for Λ = 304 nm: 0.005 at 30 K, 0.04 at 50 K, 0.14 at
  77 K, 0.58 at 150 K, 0.82 at 250 K, 0.86 at 295 K.
- `Silicon(T)` from 250 K up without `casimir_length` has the bulk k, with no size effect at all.
- A conductivity with a boundary term for each phonon (Callaway, Holland), checked against measured films:
  `experimental/phonon_conductivity.py`, experimental, not used by `silicon_conductivity`
  ([the next section](#silicon-thermal-conductivity-of-films-and-wires-8-december-2026)).

What this showed about the constants of Jansen, Kersul & Verhagen 2026 (the group's models from April 2025 and the
paper):
- **α at 30 K.** The models use -5.33e-8 1/K, from a fit in the group's notebook of material properties (erf-joined pieces,
  with White's 4.8e-5 T³ below 15 K) that follows Lyon 1977: Lyon's Table II gives -5.29e-8 at 30 K. The paper
  quotes 5.3e-8 1/K and cites Middelmann 2015 for it, but Middelmann's own fit and Table II give -5.58e-8 at 30 K
  (-40.9 and -86.2e-9 at 28.15 and 33.15 K): 5% more. The two measurements differ by up to 5% between 25 and 120 K.
  The benchmark uses Lyon (`expansion="lyon1977"`), the measurement the models' value follows; the force scales with α.
- **k at 30 K.** The 23.01 W/(m K) of the models is Matthiessen's rule with the bulk curve and Λ = 1.12 √(335 nm x
  220 nm) = 304 nm. SI §6 writes the mean free path as √(335 · 220) nm = 270 nm, without Casimir's 1.12; with
  270 nm k would be 20.6 W/(m K). The notebook's last version has Λ = 1.12 x 220 nm (k = 18.7), not what the models
  used.
- **c_p at 30 K** is Desai's 0.481 J/(mol K), as in the models (17.13 J/(kg K)).
- **dn/dT** is the room-temperature 1.85e-4 1/K in the models; Komma's value at 30 K is 7.0e-6. It enters only the
  thermo-optic shift, which the benchmark does not compare.

### Silicon thermal conductivity of films and wires (8 December 2026)

For `experimental/phonon_conductivity.py`, a conductivity summed over phonons, and its benchmark
`experimental/phonon_conductivity_benchmark.py` (results: VALIDATION.md, "Silicon conductivity of films and wires").
The papers were read on 8 December 2026 from the PDFs on the authors' pages (Stanford NanoHeat) and on arXiv: the
text with `pdftotext`, the figures from pages rendered at 300-400 dpi, the points located on a pixel grid and the
axes calibrated on their tick marks. **[read]**: the paper itself; **[via]**: cited by a paper read, not read;
**[memory]**: not checked against its source.

**The model's inputs**

| What | Source | Where | Value |
| --- | --- | --- | --- |
| dispersion | Pop, Dutton & Goodson, J. Appl. Phys. 96, 4998 (2004), [doi 10.1063/1.1788838](https://doi.org/10.1063/1.1788838) **[read]** | Eq. (2) and Table I, p. 5001; fit to the neutron data of Fig. 4 along (100), used isotropically to q = 2π/a, a = 5.431 Å (p. 5000) | ω = ω0 + v_s q + c q²; LA 0, 9.01e5 cm/s, −2.00e-3 cm²/s; TA 0, 5.23e5, −2.26e-3; LO 9.88e13 rad/s, 0, −1.60e-3; TO 10.20e13, −2.57e5, 1.11e-3 |
| isotope scattering, the form of Umklapp | Mingo, Phys. Rev. B 68, 113308 (2003), [doi 10.1103/PhysRevB.68.113308](https://doi.org/10.1103/PhysRevB.68.113308), arXiv cond-mat/0308587v1 **[read]** | Eq. (13) and below it | τ⁻¹ = A ω⁴ + B ω² T e^(−C/T); A = 1.32e-45 s³ "analytically determined from the isotope concentration, and it should not be adjusted", from Holland 1963 **[via]**; his B = 1.73e-19 s/K, C = 137.3 K fitted with the dispersion of a Harrison potential (refitted here) |
| films | Asheghi, Touzelbaev, Goodson, Leung & Wong, J. Heat Transfer 120, 30 (1998), [doi 10.1115/1.2830059](https://doi.org/10.1115/1.2830059) **[read]** | Eqs. (3)-(5), p. 33 | each mean free path reduced by Fuchs-Sondheimer's F(d/ℓ, p) (Sondheimer, Adv. Phys. 1, 1 (1952) **[via]**) |
| rough surfaces | the same | Eq. (6), p. 34 | p = exp(−16π³η²/λ²) (Berman, Foster & Ziman, Proc. R. Soc. A 231, 130 (1955), [doi 10.1098/rspa.1955.0161](https://doi.org/10.1098/rspa.1955.0161) **[via]**), "very approximately"; their η of 0.5 and 1 nm for BESOI, 1 nm "effectively ... completely diffuse" to 20 K (p. 35) |
| a specular beam | Berman, Foster & Ziman 1955; Ziman, Electrons and Phonons (1960) **[memory]** | | Λ (1+p)/(1−p) |

**Ju & Goodson, Appl. Phys. Lett. 74, 3005 (1999), [doi 10.1063/1.123994](https://doi.org/10.1063/1.123994)**
**[read]**. Silicon layers of p-type (111) BESOI wafers (SOITEC), thinned by oxidation and etching to 74-240 nm (p.
3005, Fig. 1), thickness within 5%, heat along (110); purity and crystal quality "comparable with those of bulk
samples". In-plane k at room temperature from metal bridges of 0.8-10 µm on the layer (3ω-type). **MEAS [fig]**,
Fig. 2 (k against thickness at T = 300 K, log thickness axis; error bars about ±13 W/(m K)):

| thickness (nm) | 78 | 85 | 143 | 154 | 239 | 246 |
| --- | --- | --- | --- | --- | --- | --- |
| k (W/(m K)) | 75 | 77 | 83 | 87 | 90 | 100 |

- The thicknesses read off are 3-5% above the 74 and 240 nm of the text at both ends. On the same figure, the
  triangles of Asheghi et al. (their die nos. 1 and 2, near room temperature) read 0.40 µm, 86; 0.42 µm, 101;
  0.72 µm, 125.5; 0.83 µm, 97, within 5% of the thicknesses that paper gives (0.42, 0.72, 0.83).
- Their own "GRAY" curve, Fuchs-Sondheimer with one mean free path 3k/(Cv) = 43 nm, is about 110-145 W/(m K)
  over the figure [fig]; ours, with 50 nm (`phonon_conductivity_benchmark.gray_film`), 121-144. Their curve with
  longitudinal phonons only (Holland's integrals) runs through the points.

**Asheghi, Touzelbaev, Goodson, Leung & Wong, J. Heat Transfer 120, 30 (1998), [doi
10.1115/1.2830059](https://doi.org/10.1115/1.2830059)** **[read]**. BESOI layers of die no. 1, d_s = 0.42, 0.83 and 1.6
µm, on 3 µm of buried oxide, boron below 1e15 cm⁻³ (p. 31); steady Joule heating and two aluminum thermometers (pp.
31-32). Uncertainty "near 21 percent at room temperature" and up to 25% at the lowest temperatures (p. 33); cryostat
thermometer ±0.5 K from 10 to 100 K. **MEAS [fig]**, Fig. 5 (log-log, 10-400 K, 10-1000 W/(m K)), the points nearest 20,
30, 50, 85, 150 and 300 K, T in K and k in W/(m K):

| d_s | points (T, k) |
| --- | --- |
| 1.6 µm | (20.0, 66), (29.1, 131), (49.3, 314), (83.4, 370), (153, 286), (302.4, 141) |
| 0.83 µm | (25.4, 49), (29.0, 106), (59.2, 209), (85.0, 256), (154.9, 179), (292.9, 98.5) |
| 0.42 µm | (20.0, 30), (29.4, 72), (56.6, 184), (95.3, 198), (182.7, 147), (302.4, 90) |

- The other points of each layer lie within about 10% of a smooth curve through these, more below 30 K, where k
  rises as T³ and the ±0.5 K of the thermometer is 7% in k.
- Their model, Holland's with Fuchs-Sondheimer and η = 0.5 and 1 nm, "not the result of fitting to the data",
  agrees with the 1.6 µm layer at all temperatures; the thinner two lie below it, which they put down to the
  imperfections of the epitaxial growth near the former etch stop (p. 35). At room temperature the 0.42 µm layer
  is "nearly 40 percent" below bulk.

**Bourgeois, Fournier & Chaussy, arXiv cond-mat/0608705** **[read]** (published as J. Appl. Phys. 101, 016104 (2007),
[doi 10.1063/1.2400093](https://doi.org/10.1063/1.2400093)). Wires of 130 x 200 nm, 5-15 µm long, cut from an SOI layer
thinned by oxidation (e-beam, RIE, released in HF), a NbN thermometer along the whole wire, 3ω at 4.1 Hz. **MEAS**, the
text below Fig. 3: for the 5 µm wire K(T) = 2.6×10⁻¹¹ T³ W/K above 1.3 K, fitted by their Eq. (3) (Casimir) with v_s =
4500 m/s, L = 2.5 µm ("the heat is deposited in the middle of the wire and flowed to the heat bath through two thermal
paths") and a mean free path of 0.62 µm, "larger than the dimension of the section ... specular reflections on the edge
occur". Below 1.3 K K falls below T³.
- As a conductivity, two halves of 2.5 µm in parallel: k = K (L/2) / (2 S) = 1.25×10⁻³ T³ W/(m K) [derived], 6
  times the diffuse Casimir value of this cross-section (Λ = 0.181 µm) in the phonon model, and 5.7 times the gray.

**Not obtained.** No open copy found of Li, Wu, Kim, Shi, Yang & Majumdar, Appl. Phys. Lett. 83, 2934 (2003), [doi
10.1063/1.1616981](https://doi.org/10.1063/1.1616981) (VLS wires of 22-115 nm, 20-320 K; the data Mingo compares with)
or of Liu & Asheghi, Appl. Phys. Lett. 84, 3819 (2004), [doi 10.1063/1.1741039](https://doi.org/10.1063/1.1741039)
(films of 20 and 100 nm, 20-300 K).

### Materials for heat in time and nanoparticles (11 December 2026)

The materials of the heat-in-time and nanoparticle cases (Part 6), as classes in `materials/`, a file each
(`Gold`, `Aluminium`, `Water`, `Glycerol`, `FusedSilica`, `Quartz`, `Sapphire`, `CalciumFluoride`,
`SiliconNitride`), with silicon in the visible added to `Silicon` (Green 2008; Duh 2020's n(T), k(T) at 561 nm).
Each has a **reference** thermal set (a handbook, a measurement or a manufacturer's data sheet, read at its source
on this day) and one set per paper, named after it, with what the paper used; a paper that gives only k (or only
ρ c_p) takes the rest from the reference set. The optical constants are refractiveindex.info's files (CC0), read on
this day; the formulas and tables are in `materials/optical_data.py`, and `tests/test_photothermal_materials.py`
checks each against numbers its sources print. The papers' values were read from the papers in December 2026 (Part
6 says where in each).

#### Curves in T

Two sets follow their curve in T (read December 2026, the sources in hand):

- **Air, ``Air(thermal="lemmon2004")``** (`materials.air_thermal`): k of Lemmon & Jacobsen, [Int. J. Thermophys. 25,
  21 (2004)](https://doi.org/10.1023/B:IJOT.0000022327.04529.f3), the dilute gas of Eqs. 2 and 5 (Tables I, II, IV) and
  the first two residual terms of Eq. 6 at the ideal-gas density of 1 atm; their stated uncertainty for air 5%. 26.35
  mW/(m K) at 300 K and zero density, their Table V's check value (tests); 0.0399 at 500 K, 0.0677 at 1000 K. c_p
  (`materials.air_heat_capacity`) is the ideal-gas mixture of N2, O2 and Ar in the mole fractions of Lemmon et al.'s dry
  air, [J. Phys. Chem. Ref. Data 29, 331 (2000)](https://doi.org/10.1063/1.1285884) (0.7812, 0.2096, 0.0092; 28.9586
  g/mol), each gas along the Shomate fits of the [NIST Chemistry WebBook](https://webbook.nist.gov/chemistry/) to
  NIST-JANAF (Chase 1998). The fits give NIST's tabulated c_p of N2 and O2 at 300, 500 and 1000 K to the printed 0.01
  J/(mol K); air comes out at 1005 J/(kg K) at 300 K, 1141 at 1000 K. ρ is the ideal gas at 1 atm. The default set
  ``air_1atm_293K`` is this curve at 293.15 K: k = 0.02587 W/(m K), c_p = 1004.7 J/(kg K), ρ = 1.2038 kg/m³.
- **Fused silica, ``FusedSilica(thermal="powell1966")``** (`materials.fused_silica_thermal`): k of high-purity clear
  fused quartz, Powell, Ho & Liley, Thermal Conductivity of Selected Materials, NSRDS-NBS 8 (1966), Table 14 (p.
  72), W/(cm K) x 100, 100-1400 K, linear between the rows: 1.38 at 300 K, 1.62 at 500, 1.92 at 700, 2.87 at 1000,
  6.20 at 1400; within 4% from 200 to 500 K, 8% at 900 K, 15% at 1400 K (p. 69). Measured on bulk specimens, its
  rise above about 700 K includes radiation through the glass, which a source below a micrometre does not see. ρ and
  c_p are the reference set's, held.

#### Thermal constants: the reference against the papers

| Material | k (W/(m K)) | ρ (kg/m³) | c_p (J/(kg K)) | Reference | The papers |
| --- | --- | --- | --- | --- | --- |
| Gold | 317 | 19320 | 129.06 | k: Ho, Powell & Liley, [J. Phys. Chem. Ref. Data 1, 279 (1972)](https://doi.org/10.1063/1.3253100), p. 340, recommended at 300 K, ±2% (3.18 at 298.2 K); ρ: NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer, NIST SRD 126), Table 1 (19.32 g/cm³); c_p: 25.42 J/(mol K) at 298.15 K (NBS Tech. Note 270, via WebElements) [derived 129.06] | Baffou 2011 (Table I): 317, 19320, 129; Hu & Hartland 2002: 317, 19300, 129; Ekici 2008: 320; Setoura 2013 (Table S1): 314; Rouxel 2020: 317, ρc_p 2.5 MJ/(m³ K); Panais 2023/2024: 317, 2.49; Park 2012: ρc_p 2.48. All within 1% of the reference [derived: 19300 × 129 = 2.49 MJ/(m³ K)] |
| Water | 0.60627 | 997.09 | 4181.4 | NIST Chemistry WebBook (IAPWS), 298.00 K, 0.101325 MPa (293 K: 0.59775, 998.24, 4184.2; 300 K: 0.60950, 996.56, 4180.6) | Baffou: 0.60, 1000, 4187; Hu & Hartland: 0.611, 1000, 4180; Ekici: 0.61, 1000, 4184; Setoura, Zograf, Russo: 0.6. Within 1% |
| Glycerol | 0.28311 | 1261 | 2377 | k: Berger Bioucas, Koller & Fröba, [Int. J. Thermophys. 45, 52 (2024)](https://doi.org/10.1007/s10765-024-03347-x), Table 1, 298.15 K (282.92 ± 6.36 mW/(m K) at 293.15 K); c_p: 218.9 J/(mol K) at 298.15 K (Bastos 1988, NIST WebBook; the same table has 221.9, Murthy 1977); ρ: Engineering ToolBox, 25 °C | Setoura: 0.28 |
| Fused silica | 1.38 | 2201 | 772 | Heraeus Suprasil data sheet: 1.38 at 20 °C (1.46 at 100 °C), mean c_p 0-100 °C, 2.20 g/cm³; ρ: Corning HPFS 7980, 2.201 g/cm³, as its elastic constants; Corning HPFS 7980 (2014 sheet): 1.38, 770, 2.20 (another Corning 7980 sheet: 1.30) | Zograf 2017: 0.8; Setoura: 1.0; Barella 2021: 1 (p. 14); Russo 2026: 1.38; Panais 2023: 1.4, ρc_p 1.59 MJ/(m³ K) [derived c_p 723 at 2200]. k spreads by 1.7 times |
| Crystalline quartz | 8.72 | 2648 | 744 | k: √(k∥ k⊥) of 11.7 and 6.5 at 293 K (Korth Kristalle; Crystran: 10.7 and 6.2 at 323 K); ρ: 2648.22 kg/m³ at 25 °C (IEEE UFFC; Crystran 2.649 g/cm³); c_p: Korth 744 (Crystran 710, citing Micheli 1902) | Duh 2020 (Table 1): 2648, 739, k "1.29-11.52" as a function of T (the 1.29 is the k of fused silica, not of quartz); Park 2012's quartz constants are never used in their model |
| Sapphire | 34.0 | 3986 | 779 | k: √(k∥ k⊥) of 35.1 and 33.0 at 300 K (Alkor data sheet, Korth); c_p: Ditmars et al., [J. Res. NBS 87, 159 (1982)](https://doi.org/10.6028/jres.087.012), SRM 720, at 300 K (775 at 298.15 K; NIST SCD Z00629); ρ: 3986 kg/m³, Wachtman et al. 1960, as its elastic constants (3.98 g/cm³: Alkor; NIST SCD Z00625). Other sheets: Crystran 27.21 (no axis), Valley Design 25.8 ∥ / 23.0 ⊥ at 23 °C, Kyocera 42 at 20 °C | Setoura: 42; Rouxel 2020 and Panais 2023: 25, ρc_p 3.1 MJ/(m³ K) [derived c_p 779 at 3980: the reference]; Barella: "~20". k spreads from 20 to 42: the data sheets themselves span 23-42 |
| CaF₂ | 9.71 | 3180 | 854 | Crystran data sheet (k from Ballard et al., [Rev. Sci. Instrum. 21, 905 (1950)](https://doi.org/10.1063/1.1745460)); Korth the same | Setoura: 9.72 |
| SiN (LPCVD films) | 3.0 | 3000 | 800 | Ftouni et al., [PRB 92, 125439 (2015)](https://doi.org/10.1103/PhysRevB.92.125439), arXiv 1506.01838: 50-100 nm films at 300 K, k 3 in plane (2.5 for 50 nm low-stress), c 0.8 J/(g K) (Table I), ρ 3 g/cm³ (§II). Their Table I: Mastrangelo 1990 3.2 (c 0.7), Sultan 2009 3.5, Verbridge 2006 3.2, Jain & Goodson 2008 4.5 (c 0.5), Lee & Cahill 1997 cross-plane 0.3-0.7. Bulk ceramic: k 42-122 (NIST SCD Z00588), c_p 709.5 (JANAF N-035, α-Si₃N₄), ρ 3.17 (CVD, Z00032) | Kanellopulos 2025 and Piller 2020: 3, 3000, 700; Fiedler 2025 (Table S1): 32, 3440, 700 ("bulk 3.2 gave unrealistic results"); Panais 2023/2024: 1 (fitted), ρc_p 2.13 MJ/(m³ K). Reported c_p of films 400-800 J/(kg K) (Sultan 2013 cites Zink & Hellman 2004 for 0.4 J/(g K); Ftouni's Table I gives 0.5 to Jain & Goodson) |
| Aluminium | 237 | 2699 | 897.2 | k: Ho, Powell & Liley 1972, p. 305, 300 K; c_p: NIST-JANAF Al-001, 24.209 J/(mol K) at 298.15 K; ρ: NIST X-Ray Mass Attenuation Coefficients (Hubbell & Seltzer, NIST SRD 126), Table 1 | Piller 2020: 190, 2700, 1100: k 20% below and c_p 23% above the reference (a thin film's k is lower; its c_p is not) |

#### Silicon nitride films: elastic constants and expansion (24 December 2026)

What `SiliconNitride` has, and how far it holds. The two elastic sets are of low-stress films 0.3 to 0.5 µm thick, not of
the thin stoichiometric films with about 1 GPa of stress that strings and membranes are made of.

| Quantity | Value | Source and film |
| --- | --- | --- |
| E, ν (`"reference"`) | 255 ± 5 GPa, 0.23 ± 0.02 | Edwards, Coles & Sharpe, [Exp. Mech. 44, 49 (2004)](https://doi.org/10.1007/BF02427976), Table 4: low-stress LPCVD film of MCNC (the MUMPs process), 0.5 µm thick; tensile tests, 21 for E and 18 for ν, standard deviations. Table 5, one set of wafers: tensile 257 ± 5 GPa, bulge 258 ± 1 GPa, residual stress 114-130 MPa. Their Table 2 lists 86 to 373 GPa in the literature |
| E, ν (`"vlassak1992"`) | 222 ± 3 GPa, 0.28 ± 0.05 | Vlassak & Nix, [J. Mater. Res. 7, 3242 (1992)](https://doi.org/10.1557/JMR.1992.3242): LPCVD at 785 °C and 300 mTorr, dichlorosilane to ammonia 5.2:1, 290 nm thick, residual stress 124 ± 14 MPa (square membranes) and 147 ± 25 MPa (rectangular); bulge test. Nanoindentation of the same film: 216 ± 10 GPa |
| α | 1.36e-6 1/K [derived: mean] | Kanellopulos et al., [Nano Lett. (2024)](https://doi.org/10.1021/acs.nanolett.4c02902), arXiv 2406.14222, Table 1: 1.45, 1.28, 1.06, 1.51, 1.29, 1.55e-6 for LPCVD films stressed by 174, 275, 370, 775, 815, 834 MPa; strings on silicon warmed by 0-10 K, α_Si 2.6e-6; no uncertainty given |

The E of the same six films is 173 to 243 GPa in that paper. Eichenfield et al. 2009 take α = 3.3e-6.

Not classes (the solvers have isotropic conductivity only, or the data are missing):
- **hBN** (Russo 2026: 250 in plane, to 650, and 8 across, 0.6 at 1 nm to 6.9 at 100 nm). Bulk: 420 ± 46 in plane and
  4.8 ± 0.6 across by TDTR at 300 K (Jiang et al., [PR Materials 2, 064005
  (2018)](https://doi.org/10.1103/PhysRevMaterials.2.064005)); Sichel 1976: 390 in plane; isotope-controlled 550-585
  (Yuan et al., [Commun. Phys. 2, 43 (2019)](https://doi.org/10.1038/s42005-019-0145-5)); thin flakes across the planes
  0.20 ± 0.06 at 7 nm to 8.1 ± 0.5 at 585 nm (Jaffe et al. 2023, arXiv 2103.07452). ρ 2.18 g/cm³, c_p about 0.74-0.8
  J/(g K). Needs an anisotropic conductivity.
- **Cover glass** (Schott D 263): ρ 2.51 g/cm³, mean c_p 0.82 J/(g K) (20-100 °C, D 263 T specification), n_e 1.5255;
  no k published. N-BK7: 1.114 W/(m K) at 90 °C (Schott's data sheets give k at 90 °C, TIE-31), c_p 0.858, ρ 2.51.
  A paper's "glass" is usually fused silica in its model (Zograf's ε_glass = 2.123 is Malitson's fused silica at
  632.8 nm to 2e-4).
- **Index-matching oil** (Duh's transient): ρ 1050, c_p 1760, k "0.14-0.016" (Duh Table 1), no source.

#### Optical constants

| Material | Data | Range (µm) | Checked against |
| --- | --- | --- | --- |
| Gold | Johnson & Christy, [PRB 6, 4370 (1972)](https://doi.org/10.1103/PhysRevB.6.4370), table, linear in λ | 0.188-1.937 | at 632.8 nm -11.740 + 1.261i, Zograf's -11.573 + 1.259i (1.4%, their interpolation); at 532 nm -4.681 + 2.427i. Olmon et al. 2012 (evaporated) is the other common set: at 530 nm n 0.436, k 2.213 against J&C's 0.53 interpolated 0.55, 2.22 |
| Silicon, visible | Green, [Sol. Energ. Mat. Sol. Cells 92, 1305 (2008)](https://doi.org/10.1016/j.solmat.2008.06.009), 300 K, table every 10 nm | 0.30-1.20 (used below 1.1) | Zograf's 15.072 + 0.152i at 632.8 nm is Aspnes & Studna 1983 (3.882 + 0.0196i from their rows) to 0.01; Green gives 15.007 + 0.125i (k 18% lower). At 1.1 µm Green's n 3.5420 against Frey's 3.5449 (300 K): the step where `Silicon` changes from one to the other |
| Silicon, hot, 561 nm | Duh et al., [Nat. Commun. 11, 4101 (2020)](https://doi.org/10.1038/s41467-020-17846-6), Methods, Eqs. 1-2: n = 2.88e-4 (T - 300) + 3.98, k = 1.04e-2 exp(T/353 K); ellipsometry of a 150 nm silicon-on-quartz film to 700 K, used by them to 1000 K (the forms of Hoyland & Sands 2006, their ref. 41) | 300-1000 K | at 300 K 3.980 + 0.0243i against Green's 4.042 + 0.0256i at 561 nm (4.045 + 0.0258i his 560 nm row) (the film's n 1.6% lower); k ×3.1 from 300 to 700 K. Their dn/dT 2.88e-4 against Frey's fit extrapolated to 561 nm, 3.21e-4 (11% above; `silicon_dn_dT` warns there) |
| Water | Daimon & Masumura, [Appl. Opt. 46, 3811 (2007)](https://doi.org/10.1364/AO.46.003811), 20 °C, formula | 0.182-1.129 | Hale & Querry 1973 (25 °C) 1.334 at 525 nm and 1.331 at 650 nm against 1.3357 and 1.3314 |
| Fused silica | Malitson, [JOSA 55, 1205 (1965)](https://doi.org/10.1364/JOSA.55.001205) | 0.21-6.7 | Heraeus 1.4607 (532 nm), 1.4570 (632.8 nm); Corning 7980 1.457021 (632.8 nm, 22 °C): to 1e-5 |
| Sapphire, ordinary | Malitson & Dodge, JOSA 62, 1405 (1972) | 0.20-5.0 | Crystran No 1.7717 (532 nm), 1.7659 (633 nm) |
| Quartz, ordinary | Ghosh, [Opt. Commun. 163, 95 (1999)](https://doi.org/10.1016/S0030-4018%2899%2900091-7) | 0.198-2.05 | Crystran No 1.547 (532 nm), 1.543 (633 nm) |
| CaF₂ | Malitson, [Appl. Opt. 2, 1103 (1963)](https://doi.org/10.1364/AO.2.001103), 24 °C | 0.23-9.7 | Korth 1.43288 (633 nm) |
| Glycerol | Gupta et al., Adv. Photonics Res. 2022, 2200152 | 0.40-0.71 | Rheims 1997 (from 589 nm) |
| Si₃N₄ | Luke et al., [Opt. Lett. 40, 4823 (2015)](https://doi.org/10.1364/OL.40.004823), LPCVD on oxide | 0.31-5.50 | 1.9963 at 1.55 µm; Philipp 1973 is the older stoichiometric set |
| Aluminium | Rakić, [Appl. Opt. 34, 4755 (1995)](https://doi.org/10.1364/AO.34.004755), evaporated films, table | 0.31-1.77 (the rows used) | — |

hBN's in-plane index differs by 4% between data sets at 532 nm (Grudinin 2023: 2.229, Zotev 2023: 2.133, Rah 2019
and Lee 2018: formulas): not added.

#### Other constants

- **Thermal emissivity.** SiN 50 nm: 0.05, measured by Piller et al. 2020 (absorption from 1.4 to 20 µm, Si-rich LPCVD;
  supplement) and close to Zhang et al., [Phys. Rev. Applied 14, 024072
  (2020)](https://doi.org/10.1103/PhysRevApplied.14.024072), whose model grows with the thickness (0.11 at 200 nm; "ε ≈
  0.6 ... appropriate only for bulk SiN"); Snell et al. 2022 use 0.097 for 90 nm from it. Evaporated aluminium: 0.04 at
  20 °C (Wolfe & Zissis, Infrared Handbook, via FLIR's table), 0.011 fresh under optimum conditions (Drummeter & Hass,
  quoted in NASA TM X-1379), 0.06 for 0.06 µm films (the same report). A radiating face takes its ε in `radiating={face:
  ε}`.
- **Small gold spheres: surface damping** (`Gold(radius=R)`, `gold_surface_damped`). Kreibig's correction in the form
  of Berciaud et al., [Nano Lett. 5, 515 (2005)](https://doi.org/10.1021/nl050062t) (arXiv 0704.3814, p. 5): the Drude
  part of Johnson & Christy's ε with γ(D) = γ₀ + 2 A v_F / D, ħΩ_p = 9.0 eV, ħγ₀ ≈ 70 meV, v_F = 1.4 nm/fs, and A =
  0.25, their best fit to single spheres of D = 5-33 nm in PVOH under silicone oil (n ≈ 1.5), measured by photothermal
  heterodyne absorption. The same form: Granqvist & Hunderi, [PRB 16, 3513
  (1977)](https://doi.org/10.1103/PhysRevB.16.3513), as Khlebtsov & Zarkov (arXiv 2611.37718, Eqs. 1-3) give it;
  Slyusarenko et al. (arXiv 1504.01047, Eq. 2). J&C's own Drude fit: ħω_p = 9.06 eV, τ = 9 fs (ħ/τ = 73 meV; quoted by
  Olmon et al., [PRB 86, 235147 (2012)](https://doi.org/10.1103/PhysRevB.86.235147), p. 7). A elsewhere: 0.3 for single
  rods with L_eff = 4V/S (Novo et al., [PCCP 8, 3540 (2006)](https://doi.org/10.1039/b604856k), abstract); about 0.35
  for colloidal spheres in water (Slyusarenko 2015, §3, who quote 0.6-2 from older ensembles); 3/4 for a hard-walled
  sphere (Kawabata & Kubo, as quoted by Shahbazyan, [PRB 94, 235431
  (2016)](https://doi.org/10.1103/PhysRevB.94.235431)); Derkachova et al., [Plasmonics 11, 941
  (2016)](https://doi.org/10.1007/s11468-015-0128-7) take 0.33 and attribute it to Berciaud and Novo, who print 0.25 and
  0.3. Ligands and the surrounding medium (chemical interface damping) raise A: Hövel et al., [PRB 48, 18178
  (1993)](https://doi.org/10.1103/PhysRevB.48.18178) found the width of 2 nm silver clusters 3 times larger in SiO₂ than
  free. At R = 5 nm, ħ A v_F / R = 46 meV against ħγ₀ = 70 meV, and Im ε at 520 nm rises from 2.63 to 2.91. Baffou &
  Rigneault 2011 apply none (HAL copy: no mean free path, no source for ε_Au).
- **Gold's electrons** (for §3.4): C_e = γ T_e with γ = 67.6 J/(m³ K²) (Lin, Zhigilei & Celli, [PRB 77, 075133
  (2008)](https://doi.org/10.1103/PhysRevB.77.075133), §III B, from the AIP Handbook; free electrons 62.9); g = 2.61e16
  W/(m³ K) at T_e = 300 K (their G_Au.dat; nearly constant to 3000 K); measured g: 2.2e16 (Hohlfeld 2000), 2.9e16
  (Hostetler 1999), 3.0e16 (Groeneveld 1995), 3.5-4.0e16 (Elsayed-Ali 1991), all quoted by Lin. Ekici 2008: C_e = 70
  T_e, g = 2.0e16. Baffou 2011: τ_e ≈ 1.7 ps.
- **Interface conductances G (MW/(m² K))**, for `interfaces={face: G}`: gold in water 105 ± 15 (Plech 2004, X-ray),
  "110 to 450" by optical pump-probe, "180-225" from nanobubbles (as reviewed by Arefev, Valavanis & Zhigilei, J. Phys.
  [Chem. C 130, 1042 (2026)](https://doi.org/10.1021/acs.jpcc.5c06989)); gold-SAM-water 60-190 with the work of adhesion
  (Harikrishna et al., [APL 102, 251606 (2013)](https://doi.org/10.1063/1.4812749)), hydrophobic about 50-60 and
  hydrophilic 100-180 (Ge, Cahill & Braun, [PRL 96, 186101 (2006)](https://doi.org/10.1103/PhysRevLett.96.186101), as
  quoted in a 2025 review; the PRL abstract gives Kapitza lengths, 10-12 nm and 3-6 nm); Pt in water about 130 (Wilson
  2002); gold on sapphire 45 (Stoner & Maris 1993), 65 ± 10 (Jeong 2016), 27.2 ± 0.9 and 20.8 (FDTR and 3ω, as listed in
  arXiv 2611.26129), 60-75 for disks (Rouxel 2020), 65 ± 10 (Panais 2023); on SiO₂ 120 and on Si₃N₄ 150 (Panais 2023);
  rods on quartz 140 ± 14 (Park 2012); a 9 nm gold particle in glass about 100 (Juvé 2009, Fig. 4, 1/G ≈ 9.7 m² K/GW
  read off). Baffou 2011's Fig. 7e sweeps G from 100 to 500.

### Diamond (15 December 2026)

Single-crystal diamond at room temperature, `materials.Diamond` (for [Burek
2016](#burek-et-al-optica-3-1404-2016-doi-101364optica3001404)). Read from the papers in the user's Zotero library on
15 December 2026:

| Constant | Value | Source |
| --- | --- | --- |
| (C11, C12, C44) | (1079, 124, 578) GPa, adiabatic, 25 °C | McSkimin & Andreatch, [J. Appl. Phys. 43, 2944 (1972)](https://doi.org/10.1063/1.1661636), Table III |
| density | 3512 kg/m³ at 25 °C | the same, Table II |
| (p11, p12, p44) | (−0.249, 0.043, −0.172) | Grimsditch & Ramdas, [PRB 11, 3139 (1975)](https://doi.org/10.1103/PhysRevB.11.3139): p44 = −0.172, p11 − p12 = −0.292, p11 + 2 p12 = −0.164 |
| n | 2.3875 at 300 K, the long-wavelength limit | Ruf et al., [PRB 62, 16578 (2000)](https://doi.org/10.1103/PhysRevB.62.16578) |
| (1/n) dn/dT | 3.2e-6 1/K at 300 K | the same |
| k | about 21 W/(cm K) at 300 K, natural (1.1% ¹³C) | Wei et al., [PRL 70, 3764 (1993)](https://doi.org/10.1103/PhysRevLett.70.3764), Fig. 1, read off |
| c_p | 1.462 cal/(g-atom K) = 509.3 J/(kg K) at 298.15 K | Victor, [J. Chem. Phys. 36, 1903 (1962)](https://doi.org/10.1063/1.1701288), Table II |
| α(T) | Σ X_i E(Θ_i/T), E(x) = x² eˣ/(eˣ − 1)²; X = (0.0096, 0.2656, 2.6799, 2.3303)e-6 1/K, Θ = (159.3, 548.5, 1237.9, 2117.8) K: 1.0196e-6 1/K at 293.15 K, 1.073e-6 at 300 K | Jacobson & Stoupin, [Diam. Relat. Mater. 97, 107469 (2019)](https://doi.org/10.1016/j.diamond.2019.107469), fit 1 |

- Burek 2016 (Supplement) simulate with (C11, C12, C44) = (1076, 125, 578) GPa and (p11, p12, p44) = (−0.25,
  0.043, −0.172) (their ref. 5, Lang 2009), [110] along the beam; their Eq. S3 rotates p:
  p'11 = ¼ (p11 (3 + cos 4θ) + (p12 + 2 p44)(1 − cos 4θ)).
- Near 1.5 µm the dispersion raises n by about 0.2% above its long-wavelength value: 2.380 to 2.386 at 1.55 µm by
  Peter's Sellmeier formula ([Z. Phys. 15, 358 (1923)](https://doi.org/10.1007/BF01330487), as refractiveindex.info
  gives it) [derived]. Neither Burek nor Ortiz give the n they used.
- (1/n) dn/dT at 300 K in Ruf's Table I: 3.2(7)e-6 (Ruf), 5e-6 (Narasimhan 1955), 4.04e-6 (Fontanella et al.,
  [Appl. Opt. 16, 2949 (1977)](https://doi.org/10.1364/AO.16.002949)), 6.7e-6 (Tropf & Thomas, a fit up to 784 K, which
  Ruf say overstates 300 K).
- Ortiz 2024's uniform estimate, −8.33×10⁹ rad/(s K) at 1470 nm, implies (1/n) dn/dT = 6.5e-6 1/K [derived], twice
  Ruf's; the paper gives no value. 6.5e-6 is what Iodice et al. measured on nanocrystalline diamond films, APL 89,
  081906 (2006), not cited by Ortiz.

### Piezoelectric and electro-optic constants (15 December 2026)

For `materials.GaAs`, `GaP`, `AluminiumNitride` and `LithiumNiobate` (a file each in materials/) and the benchmarks of
piezoelectric coupling. Collected on 15 December 2026. Many primary texts were not open from this
machine (Warner 1967, Kovacs 1990, Nelson & Turner 1968, Arlt & Quadflieg 1968, Berseth 1992): **[abstract]** marks a
number read in an abstract, **[via X]** one read in a later paper's copy of the table.

| Material | Constant | Value | Source |
| --- | --- | --- | --- |
| GaAs | e14 | −0.16 C/m² | ioffe.ru (GaAs, mechanical); \|e14\| = 0.16: Arlt & Quadflieg, [phys. stat. sol. 25, 323 (1968)](https://doi.org/10.1002/pssb.19680250131) [abstract] |
| GaAs | ε (static) | 12.9 at 300 K; 12.35 ± 0.09 extrapolated to 0 K | ioffe.ru; Strzalkowski et al., [APL 28, 350 (1976)](https://doi.org/10.1063/1.88755) [abstract] |
| GaAs | r41 | −1.50 ± 0.08 pm/V at 1.52 µm, −1.54 at 1.32 µm | Berseth et al., J. Appl. Phys. 71, 2821 (1992) [abstract]; clamped or not not stated |
| GaAs | r41 (others) | −1.72 at 1.09 µm (Faist & Reinhart, JAP 67, 7006 (1990)); −1.17 to −1.53 over 1.06-1.50 µm, r^T and r^S (Suzuki & Tada, [JJAP 23, 1011 (1984)](https://doi.org/10.1143/JJAP.23.1011)); \|r^T\| 1.3, \|r^S\| 1.9 at 10.6 µm (Herrit & Reedy, [MRS Proc. 152, 169 (1989)](https://doi.org/10.1557/PROC-152-169)) | [abstract] |
| AlGaAs | e14 | −0.16 − 0.065x C/m² | Balram et al., Nat. Photon. 10, 346 (2016), Supplement §II ([arXiv:1508.01486](https://arxiv.org/abs/1508.01486)), after Levinshtein et al.'s handbook; no sign convention stated |
| GaP | (C11, C12, C44), ρ | (140.5, 62.0, 70.3) GPa, 4138 kg/m³ | ioffe.ru, after Yogurtcu et al. 1981 |
| GaP | e14 | −0.1 C/m² | ioffe.ru; Stockill et al., [Nat. Commun. 13, 6583 (2022)](https://doi.org/10.1038/s41467-022-34338-x) simulate with it (their text: "−0.1 C cm⁻²", a typo of units) |
| GaP | ε (static) | 11.1 at 300 K | ioffe.ru |
| GaP | r41^S | −0.97 pm/V at 632.8 nm, 10% dispersion over 0.56-3.39 µm; \|r^T\| < \|r^S\| | Nelson & Turner, [J. Appl. Phys. 39, 3337 (1968)](https://doi.org/10.1063/1.1656779) [abstract and notes] |
| GaP | (p11, p12, p44) | (−0.23, −0.13, −0.10) at 632.8 nm; extrapolated to 1550 nm: p12 − p11 = 0.10, p44 = −0.08 | Mytsyk et al., Appl. Opt. 54, 8546 (2015) [via Schneider et al., Optica 6, 577 (2019), [arXiv:1812.00631](https://arxiv.org/abs/1812.00631), Supplement 1] |
| GaP | n | 3.05 at 1550 nm | Bond, J. Appl. Phys. 36, 1674 (1965) [via Schneider 2019] |
| AlN | (C11, C12, C13, C33, C44, C66) | (345, 125, 120, 395, 118, 110) GPa | Tsubouchi & Mikoshiba, [IEEE TSU 32, 634 (1985)](https://doi.org/10.1109/T-SU.1985.31647), pp. 636-637: fitted to surface-wave data. Their Table II's "C^E_11 = 3.95e11" is c33 mislabelled |
| AlN | (e15, e31, e33) | (−0.48, −0.58, +1.55) C/m² | the same; e15 < 0 chosen "because a positive d15 caused an unreasonably small coupling" |
| AlN | ε^S (11, 33) | 8.0e-11, 9.5e-11 F/m = 9.04, 10.73 ε₀ (ε^T33 = 12.0 ε₀) | the same |
| AlN | ρ | 3260 kg/m³ | the same, their ref. 16 |
| AlN | (r13, r33) | (+1.04, −1.52) pm/V annealed single crystal; (+0.98, −1.03) polycrystalline; about 1550 nm | Rahman et al., [Opt. Mater. Express 16, 1343 (2026)](https://doi.org/10.1364/OME.590419), Table 1. At 633 nm they quote Gräupner 1992 (r33 −0.59, r13 0.67) and Majkić (1.16, 0.11). No polarity (Al- or N-face) in any of them |
| AlN | (n_o, n_e) | (2.120, 2.160) at 1.55 µm [derived] | Pastrňák & Roskovcová, phys. stat. sol. 14, K5 (1966), Sellmeier [via refractiveindex.info] |
| LiNbO3 | c, e, ε^S: Kovacs | (C11, C12, C13, C14, C33, C44, C66) = (198.4, 54.72, 65.13, 7.88, 227.9, 59.65, 71.84) GPa; (e15, e22, e31, e33) = (3.69, 2.42, 0.30, 1.77) C/m²; ε^S 404e-12, 233e-12 F/m = 45.6, 26.3 ε₀ | Kovacs et al., IEEE Ultrason. Symp. 1990 [via Ogi et al., [J. Appl. Phys. 92, 2451 (2002)](https://doi.org/10.1063/1.1497702), Table III] |
| LiNbO3 | c, e, ε^S: Warner | (203, 53, 75, 9, 245, 60, 75) GPa; (3.7, 2.5, 0.2, 1.3) C/m²; 44.0, 29.0 ε₀ | Warner et al. 1967 [via Ogi 2002, Table III] |
| LiNbO3 | ρ | 4636 kg/m³ (Ogi, measured); 4650 (Crystal Technology) | Ogi 2002; Crystal Technology data sheet DC-12 (1999) |
| LiNbO3 | r at 633 nm | clamped (r13, r22, r33, r51) = (9, 3, 31, 28) pm/V; unclamped (10, 7, 33, 33) | Crystal Technology DC-12 |
| LiNbO3 | (n_o, n_e) | (2.2112, 2.1381) at 1550 nm, 24.5 °C [derived] | Crystal Technology DC-12, Sellmeier (it reproduces the sheet's table) |
| LiNbO3 | p at 633 nm | p11 −0.023, p12 0.076, p13 0.147, p31 0.157, p33 0.141, p14 +0.057, p41 +0.051, p44 0.126 | Krupych et al., Appl. Opt. 53, B1 (2014) [via Mys et al., [arXiv:1508.01075](https://arxiv.org/abs/1508.01075)], with c14 > 0 and the mirror plane ⟂ x |

**Voigt patterns.** Zincblende: e_x,yz = e_y,xz = e_z,xy = e14, r41 = r52 = r63 ([arXiv:2210.08381](https://arxiv.org/abs/2210.08381),
eq. 2). Wurtzite (6mm): e_x,xz = e_y,yz = e15, e_z,xx = e_z,yy = e31, e_z,zz = e33. LiNbO3 (3m), read in Ogi 2002, eqs. 1-2:
c14 at (1,4), (4,1), (5,6), c24 = −c14, c66 = (c11 − c12)/2; e_x,xz = e_y,yz = e15, e_x,xy = e_y,xx = −e22, e_y,yy = e22,
e_z,xx = e_z,yy = e31, e_z,zz = e33. The 3m r is that pattern transposed [derived, not read].

**Signs.** The equations of piezoelectricity alone do not see the sign of e (e → −e with φ → −φ), but e, r and p meet
in g0:

- **GaAs and GaP.** Nelson & Turner (note 11) take the outward normal of a Ga face as [111]: Ga at the origin, As at
  +(a/4)(1, 1, 1). Arlt & Quadflieg say the metal face charges negative under expansion along ⟨111⟩, so e14 < 0 there.
  Nelson & Turner (note 10) give e, r and p of GaP "all negative".
- **A check without a convention.** r41 and e14 change sign when the axes are inverted, p44 does not, and r41^T = r41^S
  + p44 d14 with d14 = e14/c44. With p44 < 0, \|r^T\| < \|r^S\| means e14 and r41 have one sign. GaP (Nelson & Turner)
  and GaAs at 10.6 µm (Herrit & Reedy; p44 < 0 there assumed) both show it. So e14 r41 > 0 in every convention: both
  negative here. Whether Berseth's −1.50 pm/V is r^T or r^S is not stated; r^S would then be about −1.7.
- **AlN.** No source fixes r33's sign against e33 (it depends on the film's polarity), so `AluminiumNitride` has no
  electro-optic matrix by default.
- **LiNbO3.** A turn of 180° about z changes the sign of c14, e22, r22, p14 and p41 together; Warner, Kovacs and Ogi have
  all of them positive, and so does Krupych's p (with c14 > 0). Not checked against IEEE Std 176-1987.
- **Si and diamond** (not piezoelectric; their static ε for the electrostatics around them): 11.7 and 5.7, ioffe.ru, not
  checked against a primary source.

**Devices (for the piezoelectric benchmarks).**

- Weaver et al. 2024, Supplement (Zotero U3E789XE), Table S1, in nm: MoRe 45; LiNbO3 320, X-cut; Si 220; the LiNbO3
  block 580 wide, 1200 long; the Si beam 530 wide; phononic waveguide cells a = 490, holes 320 × 187; defect cells
  a = 372, holes 188 × 181; MoRe track 130; the device axis 30° from the crystal's z. Simulated g_em up to 18 MHz and
  g_om 530 kHz; measured g_em 7.4 ± 0.9 MHz at 5.043 GHz. No material constants given.
- Bochmann et al. 2013, Supplement (Zotero 84MWFJTG): no geometry and no simulation; the 310 MHz/V tuning has no
  simulated value to compare with.
- Both papers, and the other device papers, in full: [Part 8](#part-8-piezoelectric-devices-15-december-2026).

### Surface acoustic waves (15 December 2026)

For `benchmarks.surface_waves`. Aref et al., "Quantum acoustics with surface acoustic waves",
[arXiv:1506.01631](https://arxiv.org/abs/1506.01631) (2015; the arXiv record links doi 10.1007/978-3-319-24091-6_9),
Table I, read in the ar5iv rendering of arXiv v1 on 15 December 2026 (the typeset version not read). K² is defined by 2Δv₀/v₀ = K² (Sec. III A). 300 K:

| | LiNbO3 | GaAs | quartz |
| --- | --- | --- | --- |
| cut (as headed) | Y-Z | {110}-<100> | ST-X |
| K² [%] | 4.8 [Morgan] | 0.07 [Datta] | 0.14 [Morgan] |
| v₀ [m/s] | 3488 [Datta] | 2864 [Datta] | 3158 [Datta] |
| C_S [pF/cm] | 4.6 | 1.2 | 0.56 |

[Datta]: S. Datta, Surface Acoustic Wave Devices (Prentice-Hall, 1986). [Morgan]: D. Morgan, Surface Acoustic Wave
Filters (Academic Press, 2nd ed. 2007). Neither book was read.

- The GaAs heading: the caption says the table's GaAs *devices* (its measured v_e, 2883 m/s at 300 K, 2914.3 at 10
  mK) are on {110} along <100>. The calculated 2864 m/s and 0.07% are those of (001)[110]: in Ioffe's constants
  the half-space gives 2861.6 m/s and K² 0.062% there, and 2817.4 m/s and 0.017% on (110)[001] [derived].
- 128° Y-X LiNbO3 is not in Aref's table. Royer & Valier-Brasier, Elastic Waves in Solids 1 (2022), Table 3.1, computed
  in Warner's constants, give these values. That is why the LiNbO3 cases use `LithiumNiobate(constants="warner")`:
  - YZ: 3488 m/s, K² 4.8 %;
  - 128° Y-X: 3992 m/s, K² 5.3 %;
  - ST-X quartz: 3158 m/s, K² 0.16 %.
- ST-X quartz's K² differs by source: 0.14 % (Aref), 0.16 % (Royer), 0.11 % (Laude 2020, Table 5.6). arXiv 1908.10443
  gives 0.14 % at Euler angles (0°, 132.75°, 0°) without its constants. The benchmark compares only the speed.

### Piezoelectric constants from secondary tables (15 December 2026)

[secondary: X] means quoted by X, not read in the primary source.

- **α-quartz** (`Quartz`'s mechanical and electrical constants). Bechmann 1958 [secondary: Royer Tables 1.6, 1.8; Ogi et al., J. Appl. Phys. 100, 053511
  (2006), Table II].
  - c11 86.74, c12 6.99, c13 11.91, c14 −17.91, c33 107.2, c44 57.94, c66 39.88 GPa.
  - e11 0.171 C/m². e14 is −0.0406 in Royer, −0.041 in Ogi, −0.0436 in Auld, and +0.0403 on the IEEE UFFC page
    "The Constants of Alpha Quartz" (Ward 1992). The sign follows the axis convention and the handedness.
  - Permittivities from that UFFC page: ε11^T = 39.97e-12 F/m with ε11^S − ε11^T = −0.76 gives ε11^S = 39.21e-12; ε33 is
    41.03e-12 (S = T).
  - ρ is 2648.22 kg/m³ at 25 °C (UFFC); `Quartz` has 2648, for heat too (until 24 December 2026 Crystran's 2649, which
    put the waves 1.9e-4 slower). Laude's Table 5.6 prints e11 with a typo.
- **LiNbO3, Warner et al. 1967** (`LithiumNiobate(constants="warner")`) [secondary: Royer Tables 1.6, 1.8].
  - c11 203, c12 53, c13 75, c14 9, c33 245, c44 60 GPa.
  - e15 3.7, e22 2.5, e31 0.2, e33 1.3 C/m².
  - ε11^S 38.9e-11 F/m, ε33^S 25.7e-11 F/m; ρ 4700 kg/m³.
  - Auld 1973 lists the same set.
- **LiNbO3, Andrushchak et al. 2009** (`LithiumNiobate(constants="andrushchak")`), J. Appl. Phys. 106, 073510, doi
  10.1063/1.3238507, Table II, pure LiNbO3 sample 1, from sound speeds [read Table II, Sec. II].
  - c11 199.2, c12 54.7, c13 70 ± 19, c14 7.9, c33 240 ± 11, c44 59.9 GPa (c66 72.2 = (c11 − c12)/2).
  - e15 3.67, e22 2.38, e31 0.34, e33 1.6 ± 0.9 C/m²; d15 66.6, d22 20.1 pC/N, which the set reproduces [derived].
  - ε11 44, ε33 27.9, measured, the same for pure and MgO-doped; ρ 4628 kg/m³, measured.
  - Their Table II also lists Smith & Welsh 1971 (ref. 16, doi 10.1063/1.1660528): c 203.0, 57.3, 75.2, 8.5,
    242.4, 59.5 GPa; e 3.76, 2.43, 0.23, 1.33 C/m²; d15 69.2 pC/N, Sarabalis 2020's d_YZY = 69. Not in phofo_sim:
    its ε and ρ are not in Andrushchak's table, and the paper was not read.
- **PZT-4** (`PZT("PZT-4")`), Jaffe & Berlincourt 1965 [secondary: Royer].
  - c11 139, c12 78, c13 74, c33 115, c44 25.6 GPa.
  - e31 −5.2, e33 15.1, e15 12.7 C/m².
  - ε11^S/ε0 650e-11/ε0, ε33^S 560e-11/ε0; ρ 7500 kg/m³.
  - Ansys VM231's set (below) is close to it but not the same.
- **PZT-5H** (`PZT("PZT-5H")`) [secondary: Auld; Kocbach's thesis, Table 2.1, after Vernitron Bulletin 66011/F (1976)].
  - c11 126, c12 79.5, c13 84.1, c33 117, c44 23.0, c66 23.5 GPa.
  - e31 −6.5, e33 23.3, e15 17.0 C/m².
  - ε11^S/ε0 1700, ε33^S/ε0 1470; ρ 7500 kg/m³.

### Piezoelectric statics (15 December 2026)

For `benchmarks.piezo_statics`.

**PZT-4 strip.** Ansys verification manual VM231 and its input listing; Workbench VM-WB-MECH-109 (ansyshelp.ansys.com,
read 15 December 2026). After Parton, Kudryavtsev & Senik, Electromagnetoelasticity, Applied Mechanics: Soviet
Reviews 2, p. 28.

- The strip is |x| ≤ 1 mm, |y| ≤ 0.5 mm, poled along y, under σ_x = σ1 y at x = ±l with σ1 = −20 N/mm³.
- The constants, mapped from Ansys's (x, y, z, xy, yz, xz) order to pole-along-3 notation [derived]:
  - c11 13.9, c12 7.78, c13 7.43, c33 11.5, c44 2.56, c66 3.06 ×10¹⁰ Pa;
  - e31 −5.2, e33 15.1, e15 12.7 C/m²;
  - ε11^S/ε0 728.5, ε33^S/ε0 634.7.
- The listing's own targets: S11 12.3093e-12, S13 −5.34878e-12, D31 −1.23816e-10, D33 2.91296e-10, EP33 11.3063e-9.
  The mapped set reproduces them to 3e-5.
- Results at node 3, (l, h). Target and APDL agree except where two values are given:

  | quantity | target | APDL |
  | --- | --- | --- |
  | u_x | −0.110 µm | |
  | u_y | 0.115 µm | |
  | φ | 27.378 V | 27.379 V |
  | σ_x | −10 N/mm² | |
  | E_y | −109.511 V/mm | −109.515 V/mm |

**PVDF bimorph.** MathWorks PDE Toolbox, "Deflection of a Piezoelectric Actuator" (read 15 December 2026), citing
Hwang & Park, AIAA J. 31, 930 (1993).

- The beam: 2D plane stress, L = 100 mm, two layers of 0.5 mm, the top poled −y and the bottom +y. The top edge is at
  100 V, the bottom at 0, the left end clamped.
- PVDF: E 2.0 GPa, ν 0.29, d31 2.2e-11 C/N, d33 −3.0e-11 C/N, ε^T/ε0 12. ρ 1800 kg/m³ is from Phung-Van et al.
- Tip deflection: analytic −3 d31 V L²/(8 H2²) = −33.0 µm; FE −32.90 µm.
- Phung-Van et al., Comput. Mater. Sci. 2014, doi 10.1016/j.commatsci.2014.04.068 (open author copy), Tables 1, 4, 5:
  - The same beam with e31 = 0.046 C/m² (labelled d31 there), E 2 GPa, G 1 GPa, ε 0.1062e-9 F/m.
  - Deflection at 1 V, x = 20 to 100 mm (µm): analytic 0.0136, 0.0552, 0.1224, 0.2208, 0.3451; Tzou & Tseng's 3D FE
    0.0140, 0.0546, 0.1232, 0.2193, 0.3410.
  - These are in other constants, so they are not compared.

**Shear-actuated beam.** Mahmud, IOSR J. Mech. Civ. Eng. 18(5), 22-26 (2021), [arXiv
2110.11834](https://arxiv.org/abs/2110.11834) (read 22 December 2026), simulated; after Benjeddou,
Trindade & Ohayon (1997 report; Smart Mater. Struct. 9, 328 (2000), not read).

- The beam: 100 mm long, 30 mm wide [read off Fig. 1]; aluminium faces of 8 mm (E 70 GPa, ν 0.35, ρ 2700); a 2 mm foam
  core (E 35.3 MPa, ν 0.383, ρ 32) [Table 1]. The table has the foam's modulus in GPa, most likely a misprint: the
  text calls the core flexible.
- The PZT-5H: x = 55 to 65 mm, poled along x, ρ 7500. Its elastic and piezoelectric constants are not printed.
- Loads: clamped at x = 0; 20 V across the PZT's thickness.
- Tip deflection with PZT-5H: 82.965 nm [Sec. IV].

### PZT-4 cube (15 December 2026)

For `benchmarks.pzt_cube`. Boucher, Lagier & Maerfeld, IEEE Trans. Sonics Ultrason. 28, 318 (1981), not read, via:

- **Ansys VM175** and its listing (read 15 December 2026).
  - Boucher's constants, in pole-along-3 notation [derived]: c11 13.2, c12 7.1, c13 7.3, c33 11.5, c44 2.6,
    c66 3.0 ×10¹⁰ Pa; e31 −4.1, e33 14.1, e15 10.5 C/m²; ε11^S/ε0 804.6, ε33^S/ε0 659.7; ρ 7500.
  - Measured breathing modes, Hz: short circuit 66560, 88010; open (one electrode grounded) 81590, 93410.
  - Ansys's own results: SOLID5 66447, 90709 / 84261, 96988; SOLID226 65122, 83511 / 79922, 93811.
- **Abaqus Benchmarks 1.8.1** (read 15 December 2026; its constants are images, not read). Fully electroded cube,
  quarter model, in kHz:

  | | f_r 1 | f_r 2 | f_a 1 | f_a 2 |
  | --- | --- | --- | --- | --- |
  | C3D8E 128 | 64.3 | 82.1 | 76.9 | 90.1 |
  | C3D8E 1024 | 64.9 | 86.6 | 79.4 | 92.7 |
  | C3D20E 16 | 65.1 | 88.4 | 80.2 | 94.0 |
  | C3D20E 128 | 65.1 | 88.2 | 80.1 | 93.7 |
  | Boucher FE | 67.0 | 91.9 | 83.1 | 96.8 |
  | Ostergaard FE | 65.7 | 86.5 | 81.8 | 95.2 |
  | Lerch FE | 66.0 | 87.3 | 80.5 | 94.9 |
  | Boucher measured | 66.6 | 88.0 | 81.6 | 93.4 |

### ZX-cut LiNbO3 plate (15 December 2026)

For `plate_waves.ostrovskii`. Ostrovskii, Nadtochiy & Klymko, "Plate Acoustic Waves in ZX-cut Lithium Niobate",
[arXiv:0712.1566](https://arxiv.org/abs/0712.1566) (2007), read in the arXiv PDF on 15 December 2026.

- The plate: Z-cut, waves along x, 0.493 mm thick (measured by the wafer's thickness resonances).
- The physics: the equations of motion and of electrodynamics, with zero stress and continuous normal D at the faces
  (vacuum outside).
- The constants are Auld's (their ref. 20).
- k is the inverse wavelength 1/λ (Sec. II).
- Table 1 (analytic), MHz at k = 0.10 mm⁻¹: A0 0.0560, SS0 0.4376, S0 0.6268, SA1 3.6453, A1 4.3082, S1 7.1022,
  SS1 7.2573, S2 7.6129.
- Table 2 (their FEM): 0.06, 0.44, 0.63, 3.65, 4.31, 7.10, 7.26, 7.61.

### Joshi & Jin, J. Appl. Phys. 70, 4113 (1991), [doi 10.1063/1.349133](https://doi.org/10.1063/1.349133)

For `plate_waves.joshi_jin`. Read in the PDF in the group's Zotero library on 15 December 2026.

- Y-Z LiNbO3: Y-cut plates, waves along z; the displacement has no u_2 for the surface wave, A0 and S0. Their
  constants are not named in the text; their surface-wave speeds are Warner's to 1.3e-5.
- Surface wave (Sec. II): 3487.8 m/s open, 3403.7 m/s shorted.
- Top face shorted, bottom open, a plate 5λ thick (Sec. II B, Fig. 4): A0 3403.7 m/s, S0 3488.3 m/s.
- Both faces open, h/λ = 250/52.5 = 4.76 (Sec. III, their experiment): A0 3482.36 m/s, S0 3494.68 m/s, beat length
  14.84 mm.

### Kuznetsova et al., IEEE TUFFC 48, 322 (2001), [doi 10.1109/58.896145](https://doi.org/10.1109/58.896145)

For `plate_waves.kuznetsova`. Read in the PDF's scanned text (OCR) in the group's Zotero library on 15 December 2026.

- LiNbO3 and LiTaO3 plates in Kovacs's constants (their ref. 13); A0, SH0 and S0 against the propagation direction
  for Z-, Y- and X-cuts (Figs. 2-7, curves only).
- Table III, Y-X LiNbO3, the SH0 wave:

  | hf (m/s) | 234 | 345 | 440 | 557 | 636 | 737 | 962 | 1635 | 1678 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | v open (m/s) | 4360.0 | 4382.8 | 4393.6 | 4403.1 | 4408.9 | 4413.7 | 4424.0 | 4448.2 | 4450.0 |
  | v shorted (m/s) | 3599.2 | 3634.1 | 3668.7 | 3712.5 | 3741.8 | 3777.6 | 3848.7 | 3989.0 | 3996.1 |
  | K² (%) | 34.9 | 34.1 | 32.9 | 31.0 | 30.0 | 28.8 | 26.0 | 20.6 | 20.4 |

  - Two more columns (hf 1276 and 1297) have open speeds 4436.0 and 4437.0 m/s in an unclear order, and their shorted
    speeds are unreadable in the scan; they are left out.
  - One OCR value read "3068.7"; the K² row and the trend make it 3668.7.
  - The measured values (their refs. 11 and 12) are not used.
- Table IV, Y-X LiNbO3, the A0 wave, open: hf 550, 1750, 2250 m/s → 2240, 3190, 3360 m/s (theory); measured 2200,
  3181, 3361 (their ref. 5).
- Shorted means one face: their K² is matched only so [derived]. ρ = 4628 kg/m³ [derived], not printed.

### Kunkel, Locke & Pikeroen, IEEE TUFFC 37, 316 (1990), [doi 10.1109/58.56492](https://doi.org/10.1109/58.56492)

For `benchmarks.pzt_disks`. Read in the PDF in the group's Zotero library on 15 December 2026.

- PZT-5H disks, t = 2.54 mm, electrodes on both faces, d/t from 0.2 to 10.
- Their code: axisymmetric, Modulef, linear triangles, 6 × 22 rectangles each split in four. They estimate their
  frequencies 1.5-2 % high: at d/t = 7 an 8 × 28 mesh gives 1-1.5 % lower, a 10 × 34 mesh another 0.5 %.
- Table I is `PZT("PZT-5H")`:
  - c11 12.60, c12 7.95, c13 8.41, c33 11.70, c44 2.30, c66 2.35 ×10¹⁰ N/m²;
  - e31 −6.50, e33 23.30, e15 17.00 C/m²;
  - ε11^S/ε0 1700, ε33^S/ε0 1470; ρ 7500 kg/m³.
- Ω = f/f0, f0 = sqrt(c44^E/ρ)/2t = 344.7 kHz.
- Printed: mode 1 at d/t = 0.2 Ω = 1.538 (FE); the length expander's series resonance Ω = 1.528; the infinite plate's
  TE series resonance Ω = 2.313, its parallel resonance 905.5 kHz.
- Read off Fig. 2 (series resonances) at 400-800 dpi, about ±0.012 in Ω [read off a figure]:
  - mode 1: d/t 1 → 1.36, 2 → 0.964, 3 → 0.682, 4 → 0.53, 5 → 0.43;
  - mode 2: d/t 1.6 → 1.672, 1.8 → 1.595, 2 → 1.548, 2.5 → 1.478, 3 → 1.408, 4 → 1.215, 5 → 1.036.
- They report no measurement here.

### Benjeddou, Trindade & Ohayon, Smart Mater. Struct. 9, 328 (2000), [doi 10.1088/0964-1726/9/3/313](https://doi.org/10.1088/0964-1726/9/3/313)

Read in the PDF in the group's Zotero library on 15 December 2026.

- The shear-actuated beam (Sec. 4): L = 100 mm, faces h/2 = 8 mm of aluminium, core 2t = 2 mm.
  - The foam: ρ 32 kg/m³, E 35.3 MPa, G 12.76 MPa.
  - The PZT-5H patch in the core, poled axially, at −20 V.
- The material properties are in their ref. [5]: Benjeddou, Trindade & Ohayon, J. Intell. Mater. Syst. Struct. 8,
  1012 (1997), not in the library. The PZT-5H constants are therefore not known.
- Tip deflection: only as a surface over actuator position and length (Fig. 2), up to 1.5e-4 mm.
- Table 1 gives natural frequencies of another beam (L 50 mm), whose materials are in their ref. [12].

## Part 2. Photonic and phononic crystal cavities

Optics, mechanics and g0 of the snowflake and nanobeam cavities: the tapers first, then each paper.

### Defect tapers

Checked against each paper's text and figures on 6 November 2026. "Centre" says whether the cavity centre (x = 0) is
on a hole or between two holes, which decides the mirror symmetry at x = 0 and the cell indexing. f(n) is the
fraction from the defect value (0) to the mirror value (1).

| Device | Centre | Profile | Reaches mirror at | Published as | Verdict |
| --- | --- | --- | --- | --- | --- |
| Chan 2012 nanobeam | On a hole (n = 0) | Smooth bell in a, hx, hy. Only the parameters are named: d, the number of defect holes, the maximum curvature of a/a_nom, hy/hx at the centre (p. 1) | n = ±8 (15 holes differ from the mirror) | Plot only (Fig. 2a) | **Reconstructed.** A smoothstep (cubic in a with power η, hole area linear in a, log(hy/hx) linear in log a) with `tapering_holes` = 8, η = 1.08 fits Fig. 2a to rms 1.9 nm in a, 0.6 nm in hx and 5.7 nm in hy. Worst is hy near the mirror end (334 vs 344 nm at n = 6, 358 vs 366 at n = 7). The group's design value of η is the best of those tried (7/1.0: 7.9 nm in a; 9/1.0: 8.2 nm) |
| Ren 2020 | Between the two smallest C-holes (n = ±1) | f = n(n − 1)/(n_d(n_d − 1)), quadratic in the distance (n − ½)a from the centre and 0 at the centre pair. "Varied quadratically with distance from the center holes" (SI Note 1) | n = 7, flat to n = 8 (Fig. 2c) | Text + design curves | **Confirmed.** `omc_ngs` and the group's earlier models implement it. The digitized design curves fit it to 0.05 nm (h_o, h_i) and 0.4 nm (w_o/2) |
| Kersul 2023, Chen 2026 | Between C-holes (n = ±1 … ±7, no n = 0) | f = exp[−9(\|n\| − n_d)²/(2 n_d²)], a Gaussian of width n_d/3 centred at the mirror end, so f(1) = 0.0367 | n = n_d = 7 | Formula (SI Eq. S1, both papers) | **Confirmed.** `omc_ngs` and the group's earlier models implement exactly this. Chen's statement that y_min is the centre-cell value contradicts its own formula |
| Safavi-Naeini & Painter 2010 (the 2014 paper's ref. [23]) | Between two cells (flat bottom of Fig. 7b) | Radius r(1 − r_d) on the two rows beside the waveguide, back to r quadratically over N_dWG rows (transverse). r_d grows quadratically along the guide from 0 to its centre value over N_d periods, **N_d counted over the whole cavity** (Fig. 7b arrow), with a kink at the mirror | ±N_d/2 periods | Text + Fig. 7 schematic: (r_d, N_d, N_dWG) = (0.03, 14, 5) | **Mostly reproducible.** Left open: exactly how the transverse and longitudinal modulations combine (a product is the natural reading), and which row reaches r again for N_dWG = 5 |
| Safavi-Naeini 2014 | Not stated | "Small (3%) quadratic variation in the radius", citing the 2010 scheme. That is r_d = 0.03, as in 2010; N_d and N_dWG are not given | Not stated | Text only | **Not reproducible on its own.** Its simulated values differ from the 2010 design (195 vs 205.6 THz, 9.35 vs 9.50 GHz, g0 250 vs 292 kHz), and its features are "slightly rounded", so it is a variant. Use the 2010 cavity instead and keep the 2014 paper for the crystal bands |
| Chan 2009 zipper | On a hole | Only a is graded: a/a_m = 0.9 + 0.1 (k/7.5)², k the distance of each period's midpoint from the centre hole in periods. Fits Fig. 1c, which drops to ≈ 0.975 at the first defect period and is 0.90 at the centre. Holes are fixed rectangles 267 × 400 nm: the stated 25.4% filling equals 267·400/(600·700) [derived], where ellipses would give 20.0% | First mirror period (k = 7.5), continuous | Text ("quadratic grade", central 15 holes, 0.9 a_m) + Fig. 1c | **Confirmed** to plot accuracy |
| Eichenfield 2009 | On a hole (same design family) | Lattice "varied harmonically from the centre to the ends" | Not stated | Text only | Use Chan 2009's profile. Eichenfield is measured context only |
| Balram 2014, circular holes | On a hole (n = 0) | Radius parabolic in hole number, 125 nm at n = 0 to 83 nm at \|n\| = 10, with a kink at the mirror (Fig. 3b). a fixed | \|n\| = 10 | Text ("quadratic grading") + Fig. 3b | **Confirmed** to plot accuracy. w and a are not in the main text |
| Balram 2014, elliptical holes | On a hole (n = 0) | The text says quadratic grades in a, hx, hy. Fig. 3f looks S-shaped instead: a rises 2, 8, 15, 20, 25, 25, 15 nm per hole from 350 to 460 nm and flattens into the mirror at \|n\| = 6–7. A parabola 350 + 110 (n/7)² is 5–15 nm lower at n = 3–6 | \|n\| = 7 | Text + Fig. 3f | **Inconsistent between text and figure.** Use the published g0 table (Fig. 4a) with a loose tolerance, or get the supplement first. w is not found |

Consequences for `phofo_sim.geom`:
- Tapers are named profiles of the distance from the cavity centre: `quadratic` (Ren, zipper, Balram circular),
  `gaussian` (Kersul/Chen), `chan_smoothstep` (a reconstruction). Each records whether the centre is on
  a hole or between holes, and where the mirror is reached.
- Each published taper gets a test that reproduces the paper's own numbers: the formula for Kersul/Chen, and the
  digitized figure points for Ren 2020, Chan 2012 and the zipper.

### Chan et al., APL 101, 081115 (2012), [doi 10.1063/1.4747726](https://doi.org/10.1063/1.4747726)

Silicon nanobeam with elliptical holes. Beam x along [100], y along [010], [001] SOI.

**Geometry (DESIGN, Fig. 1 caption, p. 081115-2).** hx and hy are full axes (Fig. 1a dimension lines), hx along the
beam:

| Cell | a | t | w | hx | hy |
| --- | --- | --- | --- | --- | --- |
| Mirror (nominal) | 436 | 220 | 529 | 165 | 366 |
| Defect (centre) | 327 | 220 | 529 | 199 | 170 |

- The taper is not given as a formula or a cell count. It comes from a Nelder-Mead optimization of 8 parameters
  (p. -1/-2) and is plotted in Fig. 2a [fig]:
  - a dips to about 0.75 a_nom
  - hy goes from about 0.84 to 0.39 a_nom
  - hx goes from about 0.38 to 0.46 a_nom
  - roughly 15 cells have a < a_nom
- The group's smoothstep (`chan_smoothstep`) is a reconstruction of this taper, not the paper's.
- Per-cell profile read off Fig. 2a [fig, about ±2 nm], symmetric about the centre cell n = 0, so 15 defect cells.
  hx grows about 21% and hy shrinks about 54% towards the centre: they are not fixed multiples of a. The shape looks
  like a smooth bell; the paper gives no form.

  | n | a | hx | hy |
  | --- | --- | --- | --- |
  | 0 | 327 | 199 | 170 |
  | ±1 | 333 | 199 | 177 |
  | ±2 | 343 | 195 | 191 |
  | ±3 | 358 | 189 | 215 |
  | ±4 | 379 | 182 | 251 |
  | ±5 | 402 | 175 | 297 |
  | ±6 | 424 | 169 | 344 |
  | ±7 | 434 | 167 | 366 |
  | mirror | 436 | 165 | 366 |

- Mirror cells: about 4 per side, counted on the SEM of Fig. 3c (about 23 holes in all, ±1 per side). The text does
  not give the number.
- Acoustic radiation shield (Fig. 3a caption): (ca, ch, ct, t) = (534, 454, 134, 220) nm, a square lattice of crosses.
  - The beam spans a roughly 10 × 10 µm opening and is clamped to the shield [fig].
  - The shield suppresses radiation into other symmetries, so it affects only Q_m. The paper gives no simulated Q_m,
    so the benchmark can use the bare beam.

**Material (Fig. 1 caption, p. -2).**
- (C11, C12, C44) = (166, 64, 80) GPa.
- (p11, p12, p44) = (−0.094, 0.017, −0.051).
- The refractive index is not given as a number.

**Bands (SIM, Fig. 1c, e [fig]).**
- Optical quasi-gap at X for y-symmetric modes: about 174–207 THz (cavity at about 194 THz).
- Mechanical quasi-gap for y- and z-symmetric modes: about 3.05–5.7 GHz (cavity at about 5.16 GHz).
- The breathing band starts at about 6.1 GHz at Γ.

**Cavity (SIM, p. -3).**
- ω_o/2π = 194 THz, Q_o = 2.2×10⁷ (radiation-limited).
- Ω_m/2π = 5.1 GHz, m_eff = 136 fg.
- **g0/2π = 860 kHz, with g_MB = −90 kHz and g_PE = +950 kHz** (opposite signs).
- The relative sign is probably the paper's error. phofo_sim and the group's earlier model
  both find MB and PE adding, and with them adding the paper's own values give 950 + 90 = 1040 kHz, close to the
  measured 1.1 MHz. No taper tried and neither orientation flips ours (VALIDATION.md, [Chan 2012 cavity: why MB and PE
  add](../../validation/record/nanobeams-and-disks.md#chan-2012-cavity-why-mb-and-pe-add)).
- **Chan's thesis gives other numbers for the same design.** J. Chan, *Laser cooling of an optomechanical crystal
  resonator to its quantum ground state of motion*, PhD thesis, Caltech (2012), in Zotero; Table 3.2, p. 42, design
  "5GHF", its ref. [101] being this paper. There: Ω_m/2π = 5.7 GHz (the APL has 5.1), g/2π = 780 kHz (860), g_MB =
  −90 kHz, g_PE = +870 kHz (+950), m_eff = 127 fg (136), x_zpf = 3.4 fm. Its earlier designs also have MB opposite
  PE: G2 −380 and +530 kHz, 5G −400 and +900 kHz. The text below the table says the two cannot be made to add for
  these modes.
- **Eq. (3) lacks a factor 2 in its shear terms** (thesis Eqs. 3.46–3.47 the same). It writes 2Re{E_x E_y*} p44 S_xy
  with S the tensor strain (thesis Eq. 3.41, S_ij = ½(∂q_i/∂x_j + ∂q_j/∂x_i)). But Δε_xy = −ε₀n⁴ p44 S_6 with the
  engineering shear S_6 = 2 S_xy (thesis Eq. 3.43), so the term should read 2Re{E_x E_y*} p44 · 2S_xy [derived].
  phofo_sim's three shear terms give 82 of the 968 kHz of g_PE; as written they would give 41, and g_PE 927 kHz.

**Cavity (MEAS).**
- λ = 1544.8 nm, Q_o,i = 1.22×10⁶.
- Ω_m/2π = 5.1 GHz, Q_m,i = 6.8×10⁵ (about 10 K).
- g0/2π = 1.1 MHz. The authors put the gap to the simulation down to uncertain photoelastic constants.

The group's earlier band model uses w = 530 nm; the paper has 529 nm.

### Ren et al., Nat. Commun. 11, 3373 (2020), [doi 10.1038/s41467-020-17182-9](https://doi.org/10.1038/s41467-020-17182-9)

Silicon snowflake slab with a C-hole cavity.

**Geometry.**
- t = 220 nm and snowflake (a, r, w) = (500, 205, 75) nm, DESIGN (p. 2).
- SI Note 1 says all parameters except t were rescaled afterwards to put the mode at about 1550 nm. **The rescaled
  values are not given.**
- The C-hole defect and mirror values exist only as vector design curves (Fig. 2c), digitized in
  `published-dimensions.tex` (the group's files, unpublished). `omc_ngs.geometry.DESIGNS["Ren2020"]` matches them:
  - defect cell: lArm 174.2, (wPad + 2 wArm)/2 = 160, lPad 108, wPad/2 = 88 nm
  - mirror cell: lArm 205, lPad 114, (wPad + 2 wArm)/2 = 198 nm
- Quadratic taper to the 7th C-hole, with the cavity centred between the two smallest C-holes.

**Bands (SIM, p. 2–3).**
- Crystal: TE-like gap 180–240 THz, acoustic gap 8.85–11.05 GHz.
- Waveguide: guided-mode gaps 190–210 THz and 10–10.6 GHz.

**Cavity (SIM, p. 3).** ω_c/2π = 194 THz, Q = 2.1×10⁷, Ω_m/2π = 10.27 GHz, **g0/2π = 1.4 MHz**. No MB/PE split.

**Cavity (MEAS).**
- λ = 1558.8 nm, Q_i = 5.3×10⁵.
- Ω_m/2π ≈ 10.2 GHz.
- g0/2π = 1.09 (+0.13/−0.09) MHz at room temperature, 1.18 MHz at mK.

**Material.** (C11, C12, C44) = (166, 64, 80) GPa with [100] along x, stated only for the shield. No photoelastic
constants.

**Our reproduction.**

| | earlier model, 25 nm beam mesh | Ren 2020 (SIM) | Difference |
| --- | --- | --- | --- |
| f_o | 192.226 THz | 194 THz | −0.9% |
| Ω_m/2π | 10.170 GHz | 10.27 GHz | −1.0% |
| g0/2π | 1084 kHz | 1.4 MHz | **−23%** |

The frequency offsets fit the unpublished rescaling. The g0 gap is not explained yet. It is not the mesh or the
solver: the graded mesh gives 10.1789 GHz and 1103 kHz, and the group's earlier NGSolve code gives 10.1695 GHz and
1079 kHz (the group's files, unpublished). The leads are in the reconstructed geometry. hCell 709 and
lWav 175 nm were measured on Fig. 1d (about ±10 nm), and the fillets are not published (25 nm and wSnow/2 assumed).
The digitized centre C-hole (`Ren2020_fig2c_cshape.csv`, the group's files, unpublished) has ho 174.52 and hi 108.04 nm, a gap
ho − hi of 66.5 nm.

**Ren's thesis** (H. Ren, *Cavity Optomechanics for Hybrid Quantum Systems*, PhD thesis, Caltech 2020; in Zotero),
§2.2 and §1.2.4, adds what the paper leaves out:
- The optimizer (Nelder–Mead over d, hi, wi, ho, wo and the centre C-hole's hi,c, wi,c, ho,c, wo,c; fitness −|g0|,
  Q_s > 2×10⁶) bounds ho − hi ≥ 60 nm (55 nm in some iterations) and wo/2 − wi/2 ≥ 60 nm, and "most of the local
  minima lie on the line" ho,c − hi,c = 60 nm. After each optical solve, every parameter except t, including a, r
  and w, is scaled to put the mode at about 1550 nm.
- The simulated cavity has seven snowflake rows on each side of the line and seven mirror cells at each end.
- Eq. 1.27 (g_OM,ph) writes the strain as S_ij = ∂q_i/∂r_j + ∂q_j/∂r_i, without the factor ½. If the code did the
  same, g_PE doubles.
- No MB/PE split and no material constants for the 2D cavity.

What these change in g0 is in VALIDATION.md,
[What could close the Ren 2020 g0 gap](../../validation/record/snowflake-c-hole-cavities-and-cells.md#what-could-close-the-ren-2020-g0-gap): the 60 nm slot
+2 to +4%, a doubled g_PE +37%.

### Kersul et al., APL Photonics 8, 056112 (2023), [doi 10.1063/5.0135407](https://doi.org/10.1063/5.0135407)

**Geometry.** SI Table I is **SEM-based** ("based on the SEM images of the fabricated devices") and was used for the
paper's simulations. It matches `published-dimensions.tex`.
- aSnow 500, lSnow 205, wSnow 82, wCell 512.5, hCell 736, lWav 175 nm.
- C-hole parameters (nm):

  | | lArm | wArm | lPad | wPad |
  | --- | --- | --- | --- | --- |
  | Mirror (max) | 207.5 | 106 | 114.5 | 192 |
  | Defect (min) | 195.5 | 83.5 | 110.5 | 182 |

- Gaussian taper (SI Eq. S1): Par(n) = Par_min + (Par_max − Par_min)·exp[−9(|n| − n_d)²/(2 n_d²)], with n_d = 7.
  - It runs over n = ±1 … ±7, with no n = 0 cell, so the cavity is centred between two C-holes.
  - **The centre cell is not Par_min.** At n = 1 it is Par_min + 0.0367 (Par_max − Par_min) (SI Eq. S2). "Min" is a
    formula parameter.
- 14 defect cells and 8 mirror cells. Fillets are not given.
- The coupler has 8 transition cells plus a 10 µm waveguide tapered from 200 to 360 nm.
- Only the mirror and defect regions are simulated, with π cyclic symmetry about the centre.
- hCell is defined inconsistently. Table I calls it the snowflake-to-centre separation, but Fig. S1f labels that
  distance hCell/2. The values used here follow Fig. S1f, as in `omc_ngs`.
- θ is the counter-clockwise angle from [100] to the cavity axis, with z along [001]. The devices cover 0 to π/2.

**SIM.**
- θ = 0: first-order mode 10.102 GHz, second-order 10.053 GHz (SI Fig. S4).
- g0/2π ≈ 1.0 MHz at θ = 0 and about 0.9 MHz at π/4 [fig, Fig. 3c].
- No optical wavelength, Q, m_eff or MB/PE split.

- Fig. 3b, c against θ [fig]:

  | θ | SIM Ω/2π | SIM g0/2π | MEAS Ω/2π | MEAS g0/2π |
  | --- | --- | --- | --- | --- |
  | 0 | ≈10.10 GHz | ≈1000 kHz | ≈9.99 GHz | ≈700 kHz |
  | π/8 | ≈10.27 GHz (hybridized) | falling from ≈840 kHz | 10.25 GHz | ≈420 kHz |
  | π/4 | ≈11.3 GHz | ≈900 kHz | ≈11.2 GHz | ≈450 kHz |

- SI Fig. S3: g0 changes by at most about 3% as the lattice mismatch goes from 0 to 12.5 nm.

**MEAS.** g0/2π = 650–850 kHz for the θ = 0 family. Mechanical frequencies are within 2% of the simulation.

**Material.** p11 = −0.094 only. The FEM files are on Zenodo (10.5281/zenodo.7249806).

**Our reproduction** (the group's earlier models, unpublished: `published_beam25` and `published_beam18`, θ = 0).

| | beam25 | beam18 | Kersul 2023 (SIM) |
| --- | --- | --- | --- |
| f_o, Q_o | 196.233 THz, 8.27×10⁵ | | not given |
| main mechanical mode | 10.0288 GHz | 10.0241 GHz | 10.102 GHz |
| g0 of the main mode (MB + PE) | 733.1 kHz (445.1 + 288.0) | 774 kHz | ≈1.0 MHz [fig] |
| √Σg0² within ±200 MHz | 1011 kHz | 1010 kHz | |
| modes sharing the coupling, N_eff | 4, 2.86 | 4, 2.50 | |

Four modes within 90 MHz share about 1 MHz of coupling. The main mode holds 53% of Σg0² on beam25 and 59% on
beam18, so the split belongs to the design, but the shares are converged only to about 10%. The paper's 1.0 MHz is
close to √Σg0², not to the main mode's g0.

### Chen et al., Nat. Commun. 17, 1187 (2026), [doi 10.1038/s41467-025-67956-2](https://doi.org/10.1038/s41467-025-67956-2)

**Geometry (DESIGN, SI Table I, Fig. S1 caption).** Matches `published-dimensions.tex`.
- t = 250, wCell 502, row pitch hSnow 435 (so aSnow ≈ 502 [derived]), lSnow 201, wSnow 80.4, hCell 721,
  lWav 171.5 nm.
- C-hole parameters (nm):

  | | lArm | wArm | lPad | wPad |
  | --- | --- | --- | --- | --- |
  | Mirror (max) | 203 | 104 | 112 | 188 |
  | Defect (min) | 191.6 | 82 | 108 | 168 |

- wCell, lSnow and wSnow are in the Fig. S1 caption; the rest is in Table I.
- Fillets r1 = 40 and r2 = 25 nm, named only r1 and r2. In the Fig. S1a schematic, r1 sits at the snowflake arm tips
  and the outer C-hole corners, and r2 in the notch between snowflake arms and at the inner corners by the pad.
  "Obtuse" and "acute" are our labels.
- The paper says "the length of the second half of the snowflake holes along y direction is scaled by 1.2", for the
  rows nearest the C-holes. That this is the half facing the C-holes is our reading.
- Gaussian taper as Kersul, with 14 defect cells. The SI calls y_min the centre-cell value (n = 1), which contradicts
  its own formula (see Kersul). The number of mirror and coupler cells is not given.
- Cavity x along [100].

**SIM.**
- λ = 1537.24 nm (195.02 THz).
- Ω_m/2π = 10.18 GHz.
- **g0/2π = 997 kHz** (p. 3).
- Mirror-cell gaps: photonic 170.8–203 THz, phononic 9.99–10.49 GHz (SI p. 1).
- No Q or MB/PE split.

**MEAS.** Ω_m/2π = 10.3699 GHz, κ/2π = 2.4 GHz, g0/2π = 1.0 MHz (20 mK).

**Material.** Not given.

**Our reproduction** (the group's earlier models, unpublished: `published_beam25`).

| | earlier model, 25 nm beam mesh | Chen 2026 (SIM) | Difference |
| --- | --- | --- | --- |
| f_o | 193.958 THz (1545.66 nm), Q_o 3.45×10⁶ | 195.02 THz (1537.24 nm) | −0.5% |
| Ω_m/2π | 10.2105 GHz | 10.18 GHz | +0.3% |
| g0/2π (MB + PE) | 986.3 kHz (594.7 + 391.6) | 997 kHz | −1.1% |

One mechanical mode holds the coupling (N_eff 1.00). On mesh2 the same cavity gave 10.2598 GHz and 963 kHz.

### Safavi-Naeini et al., PRL 112, 153603 (2014), [doi 10.1103/PhysRevLett.112.153603](https://doi.org/10.1103/PhysRevLett.112.153603)

**Geometry (DESIGN).**
- (d, r, w, a) = (220, 210, 75, 500) nm in the text (p. 1), but **Fig. 1(b, c) bands use r = 200 nm**.
- Waveguide: one row removed and the neighbours moved in by W = 200 nm.
- Cavity: a 3% quadratic variation of r. No cell count is given.
- Features are "slightly rounded"; no radius is given.

**Material.** Not given (MPB for the optics, finite elements for the mechanics).

**Bands (SIM).** Full phononic gap 6.9–9.5 GHz. Photonic pseudo-gap 185–235 THz for even slab modes.

**Cavity (SIM, Fig. 1g, h).** 195 THz, Ω_m/2π = 9.35 GHz, g0/2π = 250 kHz, m_eff = 4 fg, x_zpf = 15 fm.

**Cavity (MEAS).** λ = 1529.9 nm, Q_i = 1.8×10⁵, modes at 9.309 and 9.316 GHz with g0/2π = 180 and 220 kHz.

### Safavi-Naeini and Painter, Opt. Express 18, 14926 (2010), [doi 10.1364/OE.18.014926](https://doi.org/10.1364/OE.18.014926)

The design paper the 2014 PRL cites as ref. [23] for its cavity.

**Material (Sec. 2).** Isotropic silicon, E = 170 GPa, ρ = 2329 kg/m³; the Poisson ratio is not found.
n = 3.4.

**Geometry (DESIGN).**
- Crystal (d, r, w, a) = (220, 210, 75, 500) nm. The snowflakes are sharp: no fillets in Fig. 10.
- W1-like waveguide (Fig. 7a, 8): the central snowflake row is removed and the two halves are moved together by
  W = 200 nm each, so the gap between the row centres is √3·a − 2W.
- Cavity (Fig. 7, Sec. 5): (r_d, N_d, N_dWG) = (0.03, 14, 5).
  - Transverse: the two rows next to the waveguide get radius r(1 − r_d), and rows further out return
    quadratically to r. N_dWG is the number of rows taking part.
  - Longitudinal: r_d goes quadratically from 0 to its centre value over N_d lattice periods. The Fig. 7b arrow
    spans the whole dip, so N_d = 14 is 7 periods per side.
  - The Fig. 7 example has (0.4, 10, 7).
- Holes shrink in the cavity, which lowers the optical band edge and raises the mechanical one (p. 14937).

**Cavity (SIM, Sec. 5 and Fig. 10).**
- Ω_m/2π = 9.50 GHz; ω_o/2π = 205.6 THz (λ = 1.459 µm).
- m_eff = 3.85 fg, using the maximum displacement as the coordinate.
- **g/2π = 292 kHz**, the zero-point coupling g_OM·x_zpf (Sec. 4), from the **moving-boundary** formula only
  (Eq. 7, Johnson perturbation theory). The paper estimates the photoelastic part as "several orders of magnitude
  smaller". Compare 292 kHz with our g_MB only. Modern models do not find PE negligible in snowflake cavities (our
  earlier model of Ren 2020: PE 401 of 1084 kHz), so our g_PE here is a finding, not a check.
- Optical Q ≈ 5.1×10⁷. Q_m ≫ 10⁷ with 40 surrounding cells.
- Upper bound from their Eq. 14: 382 kHz.

**Bands (SIM).** Waveguide bands for W = 200 nm, r_d = 0 (Fig. 8). The crystal gap maps (Fig. 6) are around a
nominal (220, 200, 75, 500) nm, which may be the source of the r = 200 nm in the 2014 Fig. 1.

### Balram et al., Optica 1, 414 (2014), [doi 10.1364/OPTICA.1.000414](https://doi.org/10.1364/OPTICA.1.000414)

GaAs, 220 nm.

**Material.**
- (p11, p12, p44) = (−0.165, −0.14, −0.072).
- Isotropic elastic tensor with E[100] = 85.9 GPa, and an anisotropic comparison.

**Nanobeams (SIM, Fig. 4a table, [100]).**

| Design | Ω_m/2π (GHz) | g_MB/2π (kHz) | g_PE/2π (kHz) | x_zpf (fm) | m_eff (pg) | λ (nm) |
| --- | --- | --- | --- | --- | --- | --- |
| GaAs circular holes | 2.31 | −42 (text: −43) | 563 | 3.25 | 0.30 | ≈1545 |
| GaAs elliptical holes | 2.14 | −94 | 860 | 2.89 | 0.49 | ≈1535 |
| Si elliptical (E = 170 GPa) | 3.85 | −126 | 928 | 2.85 | 0.25 | — |

- Anisotropic GaAs, elliptical: [100] MB −73, PE 923, total 850 kHz; [110] MB −15, PE 1070, total 1060 kHz.
- The geometry is only in Fig. 3 [fig]:
  - elliptical design: a from about 350 (centre) to 460 nm (mirror), hx about 345 → 240 nm, hy about 235 → 340 nm
  - w is not found
  - the supplement was not checked

**Microdisks (SIM).**
- R = 1–5 µm, t = 220 nm, TE1,m modes coupled to the radial breathing mode.
- MB and PE have the **same sign**. At R = 1 µm, MB ≈ 168 and PE ≈ 198 kHz [fig], total ≈ 370 kHz.
- A disk is fully specified by R and t, so it is the cleanest test of the same-sign case.

**Sign statement (p. 417).** In disks MB and PE are "comparable in magnitude, and of the same sign". In the
optimized nanobeams "the MB contribution is opposite in sign".

**MEAS nanobeams.**
- [110]: g0/2π = 1.12 ± 0.06 MHz (SIM 1.09).
- [100]: 870 ± 45 kHz (SIM 770).

### Pennec et al., AIP Advances 1, 041901 (2011), [doi 10.1063/1.3675799](https://doi.org/10.1063/1.3675799)

The corrugated nanobeam cell of A. Martínez's group's crystals (Valencia, with Lille): a beam with a round hole in each
cell and a rectangular stub on both sides. Read 25 November 2026 from the open copy in the UPV repository
(riunet.upv.es, handle 10251/19128); the same cell, in nm, in Oudich et al., PRB 89, 245122 (2014),
[doi 10.1103/PhysRevB.89.245122](https://doi.org/10.1103/PhysRevB.89.245122) (riunet.upv.es, 10251/52418).
Benchmark `pennec2011.run_unit_cell`.

**Cell (DESIGN, complete).** Pennec's axes: z along the beam, y along the holes (the thickness), x across the width.
- In units of the period a: beam width w = a, stubs wi = 0.5a along the beam and we = 3.0a tip to tip (so a beyond
  each edge), thickness h = 0.44a, hole r = 0.3a (Fig. 2a, 3b). For telecom: a = 500 nm, we = 1500, wi = 250,
  h = 220, r = 150 nm (p. 7). Oudich, Fig. 1a: r = 0.3a, e = 0.44a, stub length L = a, width d = 0.5a, a = 500 nm.
- w = a is read from Oudich's drawing (a square block between the stubs) and from Pennec's list for a = 500 nm, which
  gives no separate w [derived]: the symbol after "w=" is lost in the PDF's text.

**Material.** Cubic Si, (C11, C12, C44) = (165.7, 63.9, 79.62) GPa, ρ = 2331 kg/m³, n = 3.47 (Pennec p. 2). The
crystal's orientation is not given; the benchmark puts [100] along the beam. Pennec's reduced mechanical frequency is
in units of c_t / a with c_t = 5844 m/s; optical in a/λ. Mechanics: stress-free surfaces; optics: 5a of air, guided
modes below the light line only.

**Gaps (SIM).**
- Full phononic gap 0.306–0.355 c_t/a (Pennec p. 4, Fig. 2a), 3.58–4.15 GHz at a = 500 nm. Oudich states 3.54–4.11
  GHz for the same cell (p. 3, Fig. 1b, which also colours the four classes EE, EO, OE, OO).
- Gap maps (Pennec Fig. 2b–e, as plots): the full gap is open for we from 2.7a to 3.7a, needs wi > 0.3a and is
  almost constant above 0.5a, needs h near a/2, and stays open for r from 0 to 0.45a.
- Photonic "oe" gap 0.270–0.337 a/λ between branches 1 and 3 (p. 6, Fig. 3b; k from 0.2 to 0.5): 1486–1855 nm in
  Oudich. "oe" is odd about the plane across the width and even about the mid-plane (vector convention: E_y even in
  y here, PEC on y = 0 and PMC on z = 0); the four lowest branches are oe, ee, oe, eo.
- Ours has a flat band in the oe class at 0.287 a/λ at X, between Pennec's edges. It is the stubs' own mode: it moves
  to 0.302 and 0.276 for stubs 0.4 and 0.6 µm beyond the edge while the lowest band stays at 0.264 (smoke, 25
  November 2026). Mercadé 2020's TE bands for a cell like this (below) show it too. Only the lower edge is compared.

**Related papers of the group, for later benchmarks.**
- Mercadé et al., [Nanophotonics 9, 3535 (2020)](https://doi.org/10.1515/nanoph-2020-0148), [arXiv
  1912.06692](https://arxiv.org/abs/1912.06692): the mirror cell w = 570, stub l = 500 (beyond the edge, Fig. 1a inset)
  and d = 250, r = 150, a = 500 nm; the defect cell l = 250, d = 163, r = 98, a = 325 nm; the taper only as a plot (Fig.
  1c). Thickness and silicon constants not given. Gaps only in Fig. 1a, b: by eye a full phononic gap of about 3.6–3.95
  GHz around the 3.82 GHz cavity mode, and a TE quasi-gap of about 175–215 THz. SIM: λ 1530 nm, Ω_m/2π 3.82 GHz, g0/2π ≈
  540 kHz; MEAS: 1522.5 nm, 3.897 GHz, g0/2π = 660 ± 70 kHz.
- Gomis-Bresco et al., [Nat. Commun. 5, 4452 (2014)](https://doi.org/10.1038/ncomms5452), [arXiv
  1401.1691](https://arxiv.org/abs/1401.1691): bands of a contour traced from an SEM image, the cell's dimensions only
  as a plot (Fig. 1b); a parabolic taper of a, r and d by the same percentage, w growing towards the centre. Not usable
  as a benchmark.
- Ortiz et al. 2024 (Part 5) simulate a crystal of this kind: `corrugated_nanobeam.published("Ortiz2024")`.

### The group's earlier models: effective mass

All use M_eff = (mirror factor)·∫ρ|u|²/max|u|²; the maximum cancels in g0, the mass region does not (g0 ∝ 1/√mass).
The snowflake (`int1` = silicon ∩ `cyl4`) and zipper models (`int1` = silicon ∩ optical cylinder) integrate only
inside the optical cylinder; NBWG and the photothermal zipper the whole silicon. phofo_sim: `moving_regions()`.
- Tethered zippers: the beam ends and tethers move outside the cylinder, so these models' g0 is too high.
- Snowflake: no difference, as the silicon outside `cyl4` is a mechanical PML, provided ours is too
  (`mechanical_strength` ≠ 0).
- The group's notes of the g0 equations have a factor 2; the models use 8.

### The group's published sliced nanobeams

Read on 25 November 2026 from their arXiv versions (the HTML text; the journal versions, the Methods of Leijssen
2017 and most supplements were not reached). Found through Crossref and arXiv, not Zotero, which holds only La
Gala 2022. Locations are sections of the arXiv text. The arXiv HTML of Leijssen 2015 prints some numbers with
doubled digits ("1111 µm"); they are read as single (11 µm), to be checked against the PDF.

| paper | device | geometry given | simulated | measured |
| --- | --- | --- | --- | --- |
| Leijssen & Verhagen, Sci. Rep. 5, 15974 (2015), [doi 10.1038/srep15974](https://doi.org/10.1038/srep15974), [arXiv 1505.00324](https://arxiv.org/abs/1505.00324) | the first sliced beam: "sliced through the middle such that it mechanically resembles a pair of doubly clamped beams" | 200 nm thick (Methods); 11 µm long, mean slit 60 nm, narrowest half-beam 80 nm (Working principle); elliptical holes (SI). No lattice constant, hole sizes or count | dω/dx ≈ 2π × 0.4 THz/nm at 60 nm (Working principle); m_eff ≈ 2.4 pg, 0.39 of the beam's; in-plane fundamental ≈ 6 MHz without stress, 1.5 and 1.9 MHz with a pad moved 10 nm (SI); g0/2π ≈ 26 MHz, ≈ 20 MHz corrected | 2.6 and 3.2 MHz; Q_o ≈ 400; g0/2π = 11.5 MHz |
| Leijssen, La Gala, Freisem, Muhonen & Verhagen, Nat. Commun. 8, 16024 (2017), [doi 10.1038/ncomms16024](https://doi.org/10.1038/ncomms16024), [arXiv 1612.08072](https://arxiv.org/abs/1612.08072) | the same kind, single-photon cooperativity ≈ 10³ | 250 nm thick (Fig. 1); slit 45–50 nm as made (Sec. 2.1); the cavity's holes taper to the mirror over 5 holes, an outcoupling grating of holes alternately 5% wider and narrower (Methods) | dω/dx ≈ 0.8 THz/nm; m_eff 1.5 pg, x_zpf 43 fm; g0/2π 35 MHz; optical decay 8.8 GHz (Sec. 2.1) | 1457.5 nm, κ/2π 20.4 GHz; g0/2π 24.7 and 25.4 MHz; modes near 3.3 MHz |
| Muhonen, La Gala, Leijssen & Verhagen, PRL 123, 113601 (2019), [doi 10.1103/PhysRevLett.123.113601](https://doi.org/10.1103/PhysRevLett.123.113601), [arXiv 1812.09720](https://arxiv.org/abs/1812.09720) | the device of Leijssen 2017 | 250 nm thick (Fig. 1) | — | 204 THz, κ/2π 20.4 GHz; 3.1081 and 3.2280 MHz; g0/2π ≈ 25 MHz |
| Mathew, del Pino & Verhagen, Nat. Nanotechnol. 15, 198 (2020), [doi 10.1038/s41565-019-0630-8](https://doi.org/10.1038/s41565-019-0630-8), [arXiv 1812.09369](https://arxiv.org/abs/1812.09369) | halves of unequal length | 250 nm device layer (Methods) | — | 192.36 THz, κ/2π 256 GHz; two in-plane modes near 2.4 MHz, 0.5 MHz apart |
| La Gala, Mathew, Neveu & Verhagen, J. Phys. D 55, 225101 (2022), [doi 10.1088/1361-6463/ac569d](https://doi.org/10.1088/1361-6463/ac569d), [arXiv 2202.10917](https://arxiv.org/abs/2202.10917) | single-mode design: two beams on shared clamps, with notches of 0, 1, 3 and 10 µm (Fig. 4) | 220 nm thick (Sec. 5); the notch lengths. No crystal, slit or width | mode frequencies against the notch only as a plot (Fig. 5c) | 10 µm notch: 2.56, 1.94 and 8.66 MHz (Fig. 5) |
| del Pino, Slim & Verhagen, Nature 606, 82 (2022), [doi 10.1038/s41586-022-04609-0](https://doi.org/10.1038/s41586-022-04609-0), [arXiv 2110.14710](https://arxiv.org/abs/2110.14710) | three mechanical modes of a sliced beam | not in the text read | — | κ/2π 320 GHz; 3.7, 5.3 and 12.8 MHz (Fig. 1) |
| Slim, Wanjura, Brunelli, del Pino, Nunnenkamp & Verhagen, Nature 627, 767 (2024), [doi 10.1038/s41586-024-07174-w](https://doi.org/10.1038/s41586-024-07174-w), [arXiv 2309.05825](https://arxiv.org/abs/2309.05825) | a chain of string modes in one sliced beam | not in the text read | — | κ/2π 320 GHz; modes 3.7 to 26 MHz |

- **None of them gives the geometry in full**, so none is a benchmark from the paper alone. Leijssen 2015 gives the
  most (length, slit, narrowest half-beam, thickness, simulated mass, frequency and g0), but no lattice constant
  or hole sizes. Not a sliced beam: Burgwal & Verhagen, [Nat. Commun. 14, 1526
  (2023)](https://doi.org/10.1038/s41467-023-37138-z) (two cavities in one optomechanical crystal beam). Shakespeare,
  Kumar & Muhonen, [Opt. Express 32, 36824 (2024)](https://doi.org/10.1364/OE.533897) (Jyväskylä) is a sliced beam too,
  already context for heat ([Part 5](#part-5-photothermal-forces-heat-and-thermo-optics)).
- **The designs are in the group's files (unpublished)** (read 25 November 2026), in
  the parametrization `geom.sliced_nanobeam` uses (position, hole_halfwidth, hole_edgehalfwidth of trapezoidal
  holes). With them two papers are benchmarks:
  1. **Leijssen 2017** (`benchmarks/leijssen2017.py`; the device of Muhonen 2019 too):
     the group's files of the fabricated beam (unpublished), Mar16-3. Its hole table
     (16 trapezoidal holes on each side, a 5-hole
     taper, the 5% double period of the paper's outcoupling grating) and its finite-element models (one for the
     mechanics, one for the optics), whose parameters give the rest: beam 16 µm long
     (`length`), 650 nm wide, 250 nm thick, rails 120 nm (`support`), slit 45 nm (`gap`; 40 nm in
     a trial run) between the outermost holes; each end on a bar 0.4 µm wide (`supbeamwidth`) before a 3 × 9
     µm hole in a pad of 18.8 × 15 µm (`supportpadsq` 15 µm and the hole), undercut 3.8 µm (`supundercut`); two
     bars 1 µm wide (`crutchwidth`) along the beam at |y| = 6.5 to 7.5 µm joining the pads; isotropic silicon,
     E = 170 GPa, ν = 0.28, ρ = 2329 kg/m³, ε = 11.7. The fixed faces are given as face numbers (317, 8, 312); the
     undercut leaves exactly the rectangle r53 (7.8 × 7.4 µm) of each pad on the oxide, which the benchmark
     clamps [derived]. Stored results: the optical mode at 2.0356×10¹⁴ + 4.31×10⁹ i Hz (Q 2.4×10⁴; a second
     solution at 2.0437×10¹⁴, 0.81 THz higher, likely the 1 nm shift behind dω/dx: what it changes is not in
     the file), and 24 mechanical modes of the whole device: 3.2405, 3.5769, 3.7032, 3.7356, 4.9050, 6.5513,
     6.8083, 7.0302, 10.157, 10.276 MHz, … (which of them are the beam's is not stored).
  2. **La Gala 2022** (`benchmarks/lagala2022.py`), mechanics only: the layout of the fabricated devices (the group's
     files, unpublished), the notch study: `g65_n*.json` and `g70_n*.json` (slit 65 or 70 nm, 650 nm wide, 220 nm thick, rails 120 nm, 29
     holes, cavity period 417.5 nm and mirror 512.7 nm, a −5% double period, a beam 2 × 15 µm), with notches of
     0, 1, 3, 10 µm and more (`notch_length` + `notch_distance_from_holes`), 1/3 of the width; the supports in
     `g65_n10.gds` and `support_n10.gds`: an arm 0.8 µm wide from y = −7 to 7 µm at the end of each notch, 3.5
     µm squares in its corners, and the bulk from |y| = 7 µm, 16 µm wide, shared with the next beam (30 µm pitch
     in `array.py`). `array.py` and `mag.py` put each design in both slits and at magnifications 1.00, 1.02 and
     1.04. Measured frequencies (common, differential mode): 1.94 and 2.56 MHz with the 10 µm
     notch (the paper's Fig. 5). The paper's simulated frequencies are only a plot (Fig. 5c).

### Notes for `published-dimensions.tex`

Every value in the table matches the papers. Five notes for the table and its text:

1. Kersul's values are SEM-based, not design values (SI p. 2). Chen's Table I is labelled "Design Parameters".
2. The "min" columns are the parameter of the Gaussian formula. The centre cell (n = 1) is
   Par_min + 0.0367 (Par_max − Par_min) (Kersul SI Eq. S2).
3. Kersul's hCell is defined inconsistently between Table I and Fig. S1f.
4. Chen calls the fillets only r1 and r2. Mapping them to obtuse and acute corners is our reading of Fig. S1a.
5. Chen does not say that the stretched half of the snowflake faces the C-holes.

## Part 3. Zippers

Two silicon nitride double-beam cavities from one group and one model.

### Chan et al., Opt. Express 17, 3802 (2009), [doi 10.1364/OE.17.003802](https://doi.org/10.1364/OE.17.003802) (zipper design)

Silicon nitride, all SIM.

**Geometry (DESIGN, p. 3808, 3812).**
- a_m 600, w 700, t 400, hx 267 (axial), hy 400, gap s 100 nm.
- Central 15 holes graded quadratically to 0.9 a_m.
- N_h = 47 (optics) or 55 (mechanics, l = 36 µm, with clamping pads).

**Material.** n = 2, ρ = 3100 kg/m³, Y = 290 GPa, **tensile stress 1 GPa**. A benchmark therefore needs prestressed
mechanics.

**Optics.**
- Bonded TE+,0 mode at a_m/λ = 0.3927 (≈ 1528 nm [derived]).
- Q⊥ saturates at 7×10⁶.
- The odd mode only in Fig. 10a [fig].

**Mechanics (Table 1, MHz).** h1d 7.91, h1c 7.94, h2d 18.2, h3d 31.8, v1c 5.95, v1d 6.15, t1d 41.0, c1c 78.6, …
(m_u = 43 pg).

The whole table, read on 17 November 2026 from the PDF of the arXiv version (0812.4683v1, `pdftotext`; the spring
constants beside them are m_u Ω² to the digits printed, so no misprint among them): v1c 5.95, v1d 6.15, v2c 12.3, v2d
12.7, v3c 19.2, v3d 20.0, h1d 7.91, h1c 7.94, h2d 18.2, h2c 18.3, h3d 31.8, h3c 32.0, h9d 167.7, h9c 168.0, t1d 41.0,
t1c 41.1, c1c 78.6, c1d 79.4.

**The mechanical model (Section 3).** N_h = 55 gives "a cavity length of l = 36 µm"; the beams are "clamped at
both ends using fixed boundary conditions at the far ends of the clamping pads" (Fig. 9; no dimensions). In
Fig. 9 each pad is one rectangle across both beams, about twice as wide as the pair of beams (3 µm) and 0.06 to
0.085 of the beam's length long (2 to 3 µm) [fig]. The h9d mode has "a half-wavelength equal to 4 µm" on the
36 µm, so l is the vibrating length. Fig. 1(b) draws the holes as rectangles, h_x along the beam; Fig. 1(c) the
local period a_nh = x(nh + 1) − x(nh), falling to 0.9 a_m over the central 15 holes. The
filling fraction is f = 25.4%, which is that of rectangular holes [derived: 267 × 400 / (600 × 700)]. The in-plane
modes are fitted with a beam of width (1 − f) w under σ. ν is not given, nor how the stress entered the model. m_u is
the mass of the two patterned beams; 43 pg is 33 µm of beam [derived].

**For us (17 November 2026).** Table 1 is not reproduced from these parameters (VALIDATION.md, "Chan 2009
zipper"): released from 1 GPa, with the pads of Fig. 9, our flexural modes are 8 to 17% high, t1 21% and c1 40%.
c1 = 78.6 MHz is below the
101.8 MHz that two rails carrying the beam's mass can reach at Y = 290 GPa, ρ = 3100 kg/m³ and l = 36 µm
[derived], so the paper's model differs from its text in something. Use it as a loose check only. Its g_OM does check
the coupling: h1d +6.0%, h3d −4.0%, h9d −7.6% (VALIDATION.md,
[Chan 2009 zipper: g_OM](../../validation/record/zippers.md#chan-2009-zipper-g_om)).

**Coupling.** g_OM in units of ω_c/λ_c: h1d 1.24, h3d 1.16, h9d 0.63. The common modes are ≈ 0. No g0.
Read on 17 November 2026 from the arXiv version's text (ar5iv):
- g_OM ≡ dω_c/du = ω_c/L_OM (Sec. 1). Eq. 3 normalizes a mode to a root mean square of 1 over the beam's length,
  u_n(r, t) = u_n(t) f_n(x) / √((1/l) ∫₀ˡ |f_n|² dx), so that "the effective motional mass is simply the total mass
  of the two nanobeams" (m_u = 43 pg).
- For the differential modes "g_OM must be defined in terms of the rate of change of cavity frequency with
  respect to half the change in slot gap" (Sec. 4): u = 1 opens the gap by 2 at a peak.
- It is computed by "averaging the displacement amplitude field pattern of the mechanical mode against the
  (normalized) optical intensity" (Johnson et al.): the moving boundary only.
- Table 1 is for the mechanical structure, N_h = 55 and s = 100 nm; the optical mode is the bonded fundamental of
  the 47-hole design (the paper does not say which it used for g_OM).
- Fig. 10b: L_OM / a_m of the static tuning (both beams moved) against the gap. The text gives one value, L_OM /
  a_m ≈ 2 "for a normalized slot gap of s̄ = 0.1", "L_OM ≈ 0.8 λ_c". At the nominal s̄ = 0.167 it is in the figure
  only.

### Eichenfield et al., Nature 459, 550 (2009), [doi 10.1038/nature08061](https://doi.org/10.1038/nature08061), with SI

**Geometry.**
- SEM (SI): l 36 µm, w 650, s 120, t 400 nm, holes 330 × 330 nm, 55 holes per beam.
- Main-text design: a = 640 nm.
- Harmonic taper without a formula.

**SIM.** h1c 8.19 MHz, h1d 8.16 MHz, m_x ≈ 43 pg, L_OM = 2.1 µm at s = 120 nm (SI: 2.09 µm from the SEM geometry).
Read again on 17 November 2026 from the arXiv version (0812.2953, ar5iv; it has no SI):
- The frequencies are FEM "when accounting for ∼0.75 GPa of internal tensile stress in the nitride film". Y, ρ,
  ν, the pads and how the stress entered are not given. The FEM is Chan 2009's: "Comparison to FEM mechanical
  simulations [Chan et al. 2008]" identifies the resonances, a manuscript in preparation then.
- L_OM = 2.1 µm is "FEM-simulated ... for s = 120 nm in Fig. 2(b)": the static tuning of the bonded mode with the
  gap, L_OM ∼ w_o e^(αs).
- g_OM is per half the change in gap, with "the effective motional mass ... the total mass of the two cantilevers
  (m_x = m_c = 43 picograms)" (Appendix 1): Chan 2009's normalization.

**MEAS.**
- λ ≈ 1543 nm, Q_i = 3.0×10⁴.
- Ω_M/2π ≈ 8 MHz.
- L_OM = 1.58 µm, g_OM/2π = 123 GHz/nm.
- No g0.

## Part 4. Prestressed mechanics: stressed silicon nitride and released films

Read on 16 November 2026. Babaei Gavan 2009 and Iwase 2012 from their PDFs (`pdftotext`); the other six from the
text of their arXiv versions (ar5iv.labs.arxiv.org), every cited number checked against that text. The zipper of
Chan 2009 (above) stays the benchmark on a fully specified 3D solid. These add strings, membranes, and the
release itself.

Two relations recur:
- A film with biaxial stress σ_film, released as a long strip held at its ends, keeps σ = σ_film (1 − ν) along the
  strip and relaxes to zero across it (Capelle 2017; Fedorov 2019, Eq. S25; Sadeghi 2019).
- A uniform doubly clamped beam of thickness h and length l under that stress, with λ = (h/l) √(E / (12 σ)):

      f_n ≈ (n / 2l) √(σ/ρ) (1 + 2λ)        the string, with the first correction for bending stiffness
      D_Q,n = 1 / (2λ + π² n² λ²)           Q = D_Q Q_int (Fedorov 2019, Eq. 12; Sadeghi 2019, Eq. 1)

### Unterreithmeier, Faust and Kotthaus, PRL 105, 027205 (2010), [doi 10.1103/PhysRevLett.105.027205](https://doi.org/10.1103/PhysRevLett.105.027205), [arXiv 1003.1868](https://arxiv.org/abs/1003.1868)

**Geometry (DESIGN, main text and Fig. 1).** Doubly clamped SiN strings, cross-section 100 nm (height) × 200 nm
(width), lengths 35/n µm with n = 1 … 7 (35, 17.5, 11.67, 8.75, 7, 5.83, 5 µm [derived]). SiN 100 nm on 400 nm
SiO2 on silicon.

**Material.** ρ = 2800 kg/m³ (from a handbook). E = 160 GPa and σ0 = 830 MPa are **fitted** to the measured
frequencies with a beam-under-tension model, so σ0 is the stress of the released string, not of the film. ν is not
given.

**MEAS.** Frequencies and Q of the modes up to m = 9 of each string, 5–100 MHz, at room temperature below
10⁻³ mbar: **only as a plot** (Fig. 2), to be digitized. The Q of all of them follows from one fitted imaginary
part of E (its value is not printed).

**Model.** No finite elements: an Euler–Bernoulli beam with tension, clamped (displacement and slope zero).

**For us [derived].** L = 35 µm: λ = 0.0115, string 7.78 MHz, with the bending correction 7.96 MHz, D_Q,1 = 41.
A 3D model with uniaxial σ0 along the string must reproduce the plotted frequencies; the strings are small enough
for tetrahedra. Done on 17 November 2026 against the paper's model (the beam equation, clamped, solved
numerically): 23 modes within 0.04% in frequency and 0.5% in U / U_bending (VALIDATION.md, "Unterreithmeier 2010
strings"). The measured points of Fig. 2 are still to be digitized.

### Fedorov et al., PRB 99, 054107 (2019), [doi 10.1103/PhysRevB.99.054107](https://doi.org/10.1103/PhysRevB.99.054107), [arXiv 1807.07086](https://arxiv.org/abs/1807.07086)

**General dilution factor (Eq. 7–9).** D_Q = 1 + ⟨W_dil⟩ / ⟨W_lossy⟩: the energy stored through the static strain
and the geometrically nonlinear part of the dynamic strain (lossless), over the linear elastic energy (lossy). For
beams: tension energy over bending energy (Eq. S22).

**Uniform beam (Eq. 12, 13).** D_Q,n = 1 / (2λ + π² n² λ²), λ² = h² / (12 ε_avg l²), ε_avg the static strain
averaged over the volume.

**Release of a beam of varying width w(x) (Eq. 18, S23–S26).** The tension is constant along the beam:
ε(x) w(x) = T / (hE), T = ε_film E (1 − ν) h / ⟨1/w⟩ with ⟨1/w⟩ the average of 1/w over the length, so
ε(x) / ε_avg = w_avg / w(x). An analytic check of the release in the thin-beam limit.

**Parameter set (Fig. 3 and SI).** Si3N4: E = 250 GPa, ν = 0.23, ρ = 3100 kg/m³,
σ_film = 1.14 GPa (ε_film = 0.46%), Q_int = 1.4×10³ at h = 20 nm (Q_int = 6900 · h / 100 nm). Beams of l = 3 mm,
h = 20 nm. The dilution factors of the modes are plotted, not tabulated.

**3D (Fig. 1, SIM).** A 3D resonator, 20 µm long, blocks of 8.5 × 7 × 4 µm joined by bridges 100 nm in diameter,
pre-strain 0.4%: "only the flexural ones experiences dissipation dilution, whereas the torsional and longitudinal
modes do not". The values are in the figure only. The 1D beam model is "in excellent agreement with a full 3D
treatment"; the software is not named.

**For us [derived].** The uniform 3 mm beam: σ = 0.878 GPa, f_1 = 88.7 kHz, λ = 3.2×10⁻⁵, D_Q,1 ≈ 1.5×10⁴. Too
thin for tetrahedra. A torsional mode with D_Q ≈ 1 beside a diluted flexural mode is a test of the energy split.

### Tsaturyan et al., Nat. Nanotechnol. 12, 776 (2017), [doi 10.1038/nnano.2017.101](https://doi.org/10.1038/nnano.2017.101), [arXiv 1608.00937](https://arxiv.org/abs/1608.00937)

**Geometry (DESIGN, main text).** SiN membranes, h = 35 … 240 nm, a few mm on a side, patterned with a honeycomb
lattice of holes of radius r = 0.26 a over about (19 × 19.5) a², a = 87 … 346 µm. The defect is of size about a,
made by removing and displacing holes: **only as a picture**. Tethers wider than 5 µm at the smallest a.

**Material.** Film stress σ ≈ 1.27 GPa, E = 270 GPa, ρ = 3200 kg/m³. ν appears as a symbol only.

**Method (SIM, Methods).** Finite elements in two steps: a stationary study of the stress redistribution from a
homogeneous σ_xx = σ_yy, then the bands of the infinite lattice or the eigenfrequencies of the device with that stress.
Q from the curvature of the mode; tripling the elements changes the integrated curvature by about 10%.

**Bands (SIM, main text).** A gap of about 20% of its centre frequency, 251 m/s · a⁻¹ (1.57 MHz at a = 160 µm
[derived]).

**MEAS, a = 160 µm.**
- Modes delocalized over the membrane outside about 1.41 … 1.68 MHz; the gap's location agrees with the simulation
  to within 2%.
- Defect modes A to E: 1.4627, 1.5667, 1.5697, 1.6397, 1.6432 MHz (Fig. 3); f_A ≈ 235 m/s · a⁻¹. Simulated
  frequencies within 2% of these, not tabulated.
- Effective masses at h = 66 nm: 4.3, 4.7, 4.4, 9.8, 7.2 ng (± 11%); a square membrane of the same fundamental
  frequency (1.46 MHz) has 4.9 ng.
- Best Q: mode E at 777 kHz (a = 320 µm, h = 35 nm, Table 1), Q = (214 ± 2)×10⁶, room temperature.

**Formulas.** Square membrane of side L: Q⁻¹ = (2λ + 2π²λ²) Q_int⁻¹ (Eq. 4), with Q_int(66 nm) = 3750 assumed.
Soft-clamped modes: Q⁻¹ = η (E/σ)(h²/a²) Q_int⁻¹ (Eq. 8), η not printed.

**For us.** The unit cell is a complete benchmark of release plus Bloch bands, once ν is chosen (0.23–0.27 in the
other papers here): the gap edges in units of m/s · a⁻¹ do not depend on a or h. The defect modes need the defect
geometry, which the paper does not give in numbers.

### Ghadimi et al., Science 360, 764 (2018), [doi 10.1126/science.aar6939](https://doi.org/10.1126/science.aar6939), [arXiv 1711.06247](https://arxiv.org/abs/1711.06247)

**Geometry (DESIGN, main text).** Si3N4 beams 20 nm thick. Uniform phononic-crystal beams: 2.6 mm long, unit cells
of length 100 µm, widths 0.5 and 1 µm alternating. Tapered beams of 4 and 7 mm. Taper (Methods):
w_max(i) = 2.3 w_min(i) ∝ 1 − (1 − α_w) exp(−i²/i0²), i the cell counted from the defect, α_w = 0.15–0.2, i0 = 8–10,
and cell length ∝ 1/√w_max(i). The defect length is not given.

**Material (Methods).** E = 250 GPa, ν = 0.23, σ_dep = 1.1 GPa; yield stress about 6 GPa. ρ is not given.
Released stress σ(x) = T / (h w(x)), T = σ_dep (1 − ν) h / ⟨1/w⟩.

**Model.** 1D Euler–Bernoulli with tension, clamped ends; no 3D model.

**MEAS.**
- Uniform crystal beam: Q ≈ 2×10⁷ for modes n ≲ 20 (Q_int ≈ 1500); the gap is at n ≈ 26, where Q ≈ 10⁸.
- Defect modes: 2.46 MHz with Q = 1.5×10⁸; 3.2 MHz on a 4 mm beam with Q·f = 8.1×10¹⁴ Hz; 1.76 MHz on a 7 mm beam
  with Q = 4.2×10⁸.
- Stress at the centre of the tapered beams tuned from 2 to 4 GPa (design). Defect-mode mass about 5 pg of 100 pg.

**For us.** Aspect ratios up to 3.5×10⁵: a target for a thin-film model, not for the 3D solid. The uniform crystal
beam (mode 26 in the gap) is the best-specified case.

### Capelle et al., Appl. Phys. Lett. 110, 181106 (2017), [doi 10.1063/1.4982876](https://doi.org/10.1063/1.4982876), [arXiv 1702.01732](https://arxiv.org/abs/1702.01732)

Measured maps of the stress anisotropy (birefringence) of released SiN, against finite elements.

- Film: stoichiometric SiN, about 210 nm, "isotropic tensile stress of ca. 1.2 GPa".
- Ribbon held at two ends: "the stress in the free direction relaxes close to zero". Near the clamp the ribbon is
  also stressed across, and the principal direction "rotates by π/4" (Fig. 2, MEAS and SIM).
- Calibration ribbon: σ = 1190 MPa before release (measured on a 238.6 nm film); after release σ (1 − ν) with
  ν = 0.27 assumed, 869 MPa [derived].
- Honeycomb membrane (holes about 200 µm): largest anisotropy in the tethers Δσ ∼ 2.3 GPa (Fig. 4, MEAS), in
  "excellent agreement" with the simulation.
- Resolution about 80 MPa. The ribbon and membrane dimensions are not given, nor E.

**For us.** A measured confirmation of what the release must give: the factor 1 − ν, zero transverse stress away
from the clamps, and stress in the tethers of a patterned membrane at about twice the film's.

### Sadeghi et al., J. Appl. Phys. 126, 165108 (2019), [doi 10.1063/1.5111712](https://doi.org/10.1063/1.5111712), [arXiv 1905.06730](https://arxiv.org/abs/1905.06730)

**Geometry.** Si3N4 strings 5 µm wide with widened clamps of radius R = 0 … 100 µm, over windows of
L_w = 500 and 800 µm (strings diagonal to the frame, h = 50 nm) and 200 and 500 µm (perpendicular, h = 56 nm).

**Material (Table 1).** E = 250 GPa, ρ = 3000 kg/m³, ν = 0.23 (assumed). Film stress σ_p ≈ 0.14 GPa (diagonal) and
0.47 GPa (perpendicular), from the string frequency through σ_p = σ / (1 − ν). Q_int from Q_mat ≈ 28000 and
Q_surf = β h, β = 6×10¹⁰ m⁻¹: about 3000.

**Method (SIM).** Finite **shell** elements, "due to the large aspect-ratios". Q = Q_int W_kin,max / W_strain
(Rayleigh), the same ratio as the dilution factor above.

**Results.** Frequencies and Q against R, measured and simulated: **only as plots** (Fig. 2–4). Q rises by about a
quarter at R = 25–40 µm for the diagonal strings and falls with R for the perpendicular ones.

**For us.** Low priority: a check of the dilution post-processing on a geometry where the string formula fails,
once a thin-film model exists.

### Babaei Gavan et al., J. Micromech. Microeng. 19, 035003 (2009), [doi 10.1088/0960-1317/19/3/035003](https://doi.org/10.1088/0960-1317/19/3/035003)

How an undercut at the clamp changes the modes of a cantilever. Low-stress LPCVD SiNx, and a cantilever carries no
film stress once released: this tests where an underetched film is held, without prestress.

**Geometry (p. 1–2).** Cantilevers 25–100 µm long, 8–17 µm wide, 74–850 nm thick, released by an isotropic dry
etch that undercuts the base by L_u (from SEM). A second set without undercut: stripes cut in a 500 nm membrane.

**Material.** E = 200 GPa from the flexural modes of the set without undercut (p. 5). In the finite-element model
E = 239 GPa ("the experimental value"), ρ = 3100 kg/m³, ν = 0.22 (p. 6).

**MEAS, flexural modes of w × L × t = 17 × 100 × 0.2 µm, in air (Table 1).**

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| f_n (MHz) | 0.032 | 0.21 | 0.59 | 1.26 | 1.90 | 2.80 | 3.90 |
| Q (air) | 2.2 | 13.3 | 35.2 | 66.2 | 92.8 | 124 | 100 |
| f_n / f_1, Euler–Bernoulli | 1 | 6.267 | 17.548 | 34.389 | 56.843 | 84.914 | 118.599 |
| f_n / f_1, measured | 1 | 6.51 | 18.29 | 35.87 | 59.15 | 87.93 | 121.54 |

Corrected for the low Q, the measured ratios are 6.34, 17.81, 36.18, 57.29, 84.42, 117.59 (p. 4). The measured
ratios do not follow from the printed f_n (0.21/0.032 = 6.56): f_n is rounded. Eq. 6 with E = 239 GPa gives
f_1 = 28.4 kHz [derived] against 32 kHz printed: use the ratios, not the absolute frequencies.

**MEAS, the undercut as an added length ΔL (p. 6, Fig. 11–12).** f_1 = a / (L + ΔL)², ΔL the same for all lengths.

| t (nm) | L_u (µm) | mode | ΔL (µm) |
| --- | --- | --- | --- |
| 500 | 10.4 | flexural 1 | 2.8 |
| 500 | 12.5 | flexural 1 | 6.7 |
| 500 | 15.4 | flexural 1 | 8.4 |
| 500 | 20.7 | flexural 1 | 11.2 |
| 200 | not printed (Fig. 12) | flexural 1, 2, 3 | 5.3, 7.8, 8.6 |
| 200 | 10 (Fig. 15) | torsional 1 | 3.7 |

All 17 µm wide. ΔL extrapolates to zero at L_u ≈ 10 µm, not at zero.

**SIM (p. 6–7, Fig. 12–14).** ANSYS, 20-node solid elements of 1–5 µm; everything released moves, the film is fixed
through its cross-section where it is not released; the base modelled with a half-width above 10 w, beyond which
ΔL no longer depends on it.
- A straight undercut edge (a stepped beam, Fig. 13a) gives ΔL through the origin, unlike the measurement.
- An isotropic etch from both sides leaves a protrusion of the substrate under the base, its tip at
  L_u = √((kτ)² − (w/2)²) from the base (etch rate k, time τ; release needs kτ > w/2). With it the model follows
  the measured ΔL, slightly high at small L_u.
- The protrusion matters up to L_u ≈ w and not for torsional modes, whose nodal line it sits on.

**For us.** The underside of a film is held along the true etch front, not along a straight line: at an undercut
of up to the beam's width the shape of that front sets the frequencies. A cantilever of 17 × (25–100) × 0.5 µm with
a 12.5 µm undercut and ΔL = 6.7 µm is a small 3D target for the clamp model.

### Iwase et al., J. Micromech. Microeng. 22, 065028 (2012), [doi 10.1088/0960-1317/22/6/065028](https://doi.org/10.1088/0960-1317/22/6/065028)

Buckling of released silicon on SOI, from the author's manuscript (MIT open access, hdl.handle.net/1721.1/81261;
no page numbers). No finite elements in the paper.

**Material and wafer.** SOITEC SOI, device layer 220 nm, buried oxide 2 µm, released with HF vapour. E = 169 GPa
(Si along ⟨110⟩). Compressive stress of the device layer **39 MPa**, from the measured buckling of beams
(Sec. 2). One copy of the Fig. 2 caption says 30 MPa; the text, abstract and conclusions say 39.

**Threshold (Sec. 2).** Doubly clamped beam: σ_c = π² E t² / (3 l²), so beams longer than l_c = π t √(E / (3 σ0))
buckle: l_c = 26.3 µm at 39 MPa. (The paper's range for t = 200 nm and 10–100 MPa, 13–41 µm, follows with
E = 130 GPa, not 169 [derived].)

**MEAS, beams of varying length (Fig. 2b, as a plot).** l = 4, 10, 20, … 100 µm, buckled up or down; plotted
against l_eff = l + 23 µm, the 23 µm being the undercut. Fitted with the post-buckling deflection of Fang & Wickert
1994, δ_max = (2 l_eff / π) √(σ0/E − π² t² / (3 l_eff²)) (the formula is garbled in the extracted text; this form
reproduces the paper's l_c). Up and down differ by about 80 nm, put down to a stress gradient and a moment at the
ends. Measured with a 3D optical profilometer (Olympus LEXT OLS4000, Sec. 2); from what reference level the
deflection is taken (the surrounding surface or the beam's anchors), the paper does not say. The undercut is
"estimated" at 23 µm, with no method given, and not said to be per end or in total.

**Read off Fig. 2b** (1 December 2026, from the figure as an image, by marker colour, calibrated on its ticks;
±1 µm, ±0.01 µm). The figure plots its 11 beams at x = 32.3, 38.3, 48.3, …, 128.3 µm, which pairs them one to one
with the drawn lengths at **l + 28.3 µm**, not the l + 23 of its caption [derived]; compare by drawn length. The
deflection (µm), up / down:

| l (µm) | 4 | 10 | 20 | 30 | 40 | 50 | 60 | 70 | 80 | 90 | 100 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| up | 0.073 | 0.251 | 0.432 | 0.567 | 0.651 | 0.745 | 0.833 | 0.911 | 0.969 | 1.007 | 1.068 |
| down | – | – | 0.376 | 0.522 | 0.606 | 0.709 | 0.741 | 0.843 | 0.899 | 0.965 | 0.996 |

The dashed fit line of the figure lies between the formula at 30 and at 39 MPa evaluated at the plotted x.

**MEAS, beams 100 µm × 3 µm × 220 nm (Sec. 3, Fig. 4).**

| Beam | largest out-of-plane deflection (nm) |
| --- | --- |
| straight | 1212 |
| several narrow straight beams | 1211 |
| 8 curved beams 200 nm wide ("Type 2") | 280 |
| 15 lateral beams 200 nm wide ("Type 3") | 114 |

The formula gives 1162 nm for the straight beam with l_eff = 123 µm, and 933 nm with l = 100 µm [derived]: the
undercut is needed to reach the measured value.

**MEAS, photonic-crystal membrane (Sec. 3, Fig. 1b and 5).** 30 × 30 µm, 220 nm thick, holes of r = 200 nm at
a = 1 µm, on four beams 15 µm long and 3 µm wide: 568 nm with straight beams, 49 nm (Type 2) and 33 nm (Type 3).

**For us.** The cleanest published target for the release of silicon: one stress, one modulus, a length.
- The buckling check: a beam of l_eff = 26.3 µm at 39 MPa sits at the threshold.
- The nonlinear release: 1212 nm for the 100 µm beam, with the undercut modelled.
- The paper uses one modulus, E = 169 GPa, silicon's along ⟨110⟩; the orientation of the beams is not stated.

### Hui et al., Microsyst. Nanoeng. 12, 132 (2026), [doi 10.1038/s41378-026-01277-2](https://doi.org/10.1038/s41378-026-01277-2)

SOI cantilevers and microbridges lifted by the buried oxide at their anchors, from the open-access PDF (`pdftotext`)
and its Supplementary Information (a .docx, read 8 December 2026 with its tables).

**Wafer.** Smart Cut SOI (Suzhou Rdmicro): device layer 1.0 µm, buried oxide 3.0 µm, handle 400 µm. Released in 49%
HF. Their model of the wafer's process (oxidation 1050 °C, implantation 550 °C, anneal 1100 °C) leaves the oxide at
**about −380 MPa** (weakly dependent on thickness) and the device layer at a few tens of MPa tensile at most [paper,
Fig. 1]; they model the device layer as unstressed and the oxide as the source. Silicon's modulus and orientation
not given.

**Mechanism (their Eqs. 1–13).** The oxide, pushing out at the edge the undercut leaves, acts on the released
silicon as an axial force and a moment over a short length L_e: cantilevers lift linearly with length, microbridges
as A L / (1 − B L²). Fitted to their own FEM (1 µm on 3 µm, −380 MPa): t_e = 48.1 nm, L_e = 4.08 µm, η = 0.85.

**Geometry (Fig. 5b, c; Fig. 6).** A microbridge is the strip of device layer between two slots etched through it,
as long as the bridge; a cantilever leaves the straight edge of the bulk. Undercut ("over-etching", from the
micrographs): **~20 µm** around the bridges' slots, **15 µm** at the cantilevers' roots. The oxide's edge is a
trapezoid (wet etch): in the SEM of Fig. 6b the anchor is 16.0 µm wide at its top and 29.4 µm at its bottom, so it
reaches **6.7 µm** further in at the bottom on each side [read off the image in pixels against its 10 µm bar; its
"15 µm" label spans 16.3 µm]. Supplementary Fig. S2 models two anchors of top 15 µm, bottom 25 and 35 µm. **Widths
are not given**; from Fig. 6 in pixels [derived]: the bridge's strip ~15.6 µm and its slots ~6 µm (the scale bar,
the box and the 20 µm label agree, 3.27 px/µm); the cantilevers 3.3 to 6.2 µm wide, 17 to 30 µm apart (the scale
bar with the inset box, and the 15 µm label, disagree by a factor 1.9).

**MEAS (Supplementary Tables S1–S3; confocal profilometer, Sensofar S neox; five samples each, three for S3).** The
lift against the unreleased surface; the means (nm), with their FEM:

| bridge length (µm) | 50 | 60 | 70 | 80 | 90 | 100 | 110 | 120 | 130 | 140 | 150 | 160 | 170 | 180 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| measured | 118.2 | 131.4 | 153.9 | 168.2 | 188.7 | 213.9 | 242.9 | 266.4 | 291.8 | 321.7 | 362.3 | 395.5 | 450.4 | 473.9 |
| their FEM | 117.3 | 130.3 | 144.1 | 163.5 | 181.1 | 204.4 | 228.1 | 259.3 | 287.3 | 322.3 | 353.2 | 388.1 | 421.5 | 448.9 |

| cantilever length (µm) | 10 | 15 | 20 | 25 | 30 | 35 | 40 | 45 | 50 | 55 | 60 | 65 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| measured, tip | 74.9 | 88.3 | 103.4 | 114.7 | 124.9 | 136.6 | 151.5 | 161.9 | 177.9 | 193.6 | 207.8 | 225.8 |
| their FEM | 67.2 | 79.4 | 91.8 | 103.9 | 116.0 | 127.8 | 139.4 | 150.4 | 166.1 | 178.5 | 191.3 | 203.4 |
| measured, near the root (S3) | 26.8 | 26.8 | 26.6 | 26.9 | 26.0 | 26.5 | 26.9 | 26.2 | 25.5 | 26.3 | 25.9 | 26.0 |

None of the bridges buckled (to 180 µm; their linear model puts the onset at 174 µm). Cantilevers shorter than 10 or
longer than 65 µm stuck. The near-root values do not fit the tips: a line through the tips meets zero length at
47 nm [derived], so S3 is probably taken from another baseline (Fig. 8e's profile starts some 10 nm above zero).
Also measured: a Raman map of a plate on a rail anchor (Fig. 7: ~+100 MPa over the anchor, compressive in the free
span; 0.0023 cm⁻¹/MPa), and stress-isolation beams (180 µm bridge 450 → 30 nm; 60 µm cantilever ~200 → <40 nm).

**For us.** A third wafer for the oxide's −380 MPa (after La Gala's and Iwase's), thicker (1 µm on 3 µm), with
cantilevers (no buckling, a linear release) as well as bridges below their onset.
- The lifts depend most on the oxide edge's taper, which only the SEM gives.
- Their FEM is a second reference beside the measurement: their cantilevers sit 6 to 11% below what they measured.

The three papers below are thin films, 20 to 80 nm thick and millimetres across: benchmarks for the thin-film
(plate) model, which releases the film stress in plane stress and then finds the out-of-plane modes with bending
and geometric stiffness, not for solid elements. Read on 17 November 2026 from the PDFs of the arXiv versions
(`pdftotext`); every table and every figure cited was checked on the rendered page.

### Reinhardt et al., Phys. Rev. X 6, 021001 (2016), [doi 10.1103/PhysRevX.6.021001](https://doi.org/10.1103/PhysRevX.6.021001), [arXiv 1511.01769v4](https://arxiv.org/abs/1511.01769v4)

**Geometry (DESIGN and SEM, Sec. I, Fig. 1).** A square window of side w through a 675 µm silicon wafer (KOH), a
central pad of "diameter" d, and four tethers of width a from the pad to the corners of the window, along its
diagonals (optical image Fig. 1a; the text has "corner clamping points").
- The device of Fig. 1 and 2: w = 3 mm, d = 100 µm, a = 2.1 µm (SEM, near the pad), thickness 80 nm. The film is
  100 nm as deposited; a last HF dip takes about 10 nm off every exposed surface (Appendix I).
- Tether length: "long (∼2 mm)". Half the diagonal of the window is 2.12 mm [derived].
- Fillets: "nominally circular; on the central pad their radius defines the pad diameter d and the corner fillets
  are defined to have a quarter of this radius". **No radius is printed.** In Fig. 1(i) d is the distance between
  opposite arcs of the pad. If each arc is tangent to the edges of the two tethers it joins,
  R = (d/2 − a/√2) / (√2 − 1) = 117 µm for d = 100 µm and a = 2.1 µm, and the corner fillets are 29 µm
  [derived, our reading of the rule].
- Overhang: the nitride reaches 4.6 µm beyond the etched silicon (SEM, Fig. 1(iii)). Whether w is the opening in
  the silicon or in the nitride is not said (9 µm in 3 mm).

**MEAS, fundamental mode s1 of four trampolines (Table I).**

| w (µm) | d (µm) | a (µm) | f (kHz) | τ_m (s) | Q_m | m_eff (ng) | K_eff (N/m) | S_F (aN/√Hz) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 375 | 100 | 1.4 | 196.3 | 8 | 5×10⁶ | 2.5 | 3.8 | 101.8 |
| 750 | 100 | 1.6 | 101.9 | 25 | 8×10⁶ | 3.0 | 1.2 | 62.3 |
| 2400 | 90 | 2.0 | 51.5 | 238 | 39×10⁶ | 3.7 | 0.4 | 22.4 |
| 3000 | 100 | 2.1 | 40.9 | 350 | 45×10⁶ | 4.0 | 0.3 | 19.5 |

The table has no thickness: 80 nm is stated for the w = 3000 µm device only. τ_m is the ringdown time of the
amplitude: Q = π f τ_m and K_eff = m_eff (2π f)² give the printed Q_m and K_eff of all four rows [derived].

**SIM and MEAS, the modes of the w = 3 mm, 80 nm device (Fig. 2c, printed as a table).**

| Mode | s1 | t1 | a1 | s2 | t2 | a2 | s3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| f measured (kHz) | 40.9 | 127.4 / 128.1 | 130.8 | 148.4 | 250.5 / 250.9 | 259.7 | 273.2 |
| f simulated (kHz) | 40.8 | 128.7 | 130.5 | 148.5 | 252.0 | 259.8 | 273.7 |
| τ_m (s) | 350 | 110 | 61 | 54 | 29 | 23 | 23 |
| Q_m | 45×10⁶ | 44×10⁶ | 25×10⁶ | 25×10⁶ | 23×10⁶ | 19×10⁶ | 20×10⁶ |
| m_eff (ng) | 4.0 | 1.0 | 1.9 | 2.0 | 1.2 | 1.9 | 1.9 |
| K_eff (N/m) | 0.3 | 0.6 | 1.2 | 1.7 | 3.0 | 5.1 | 5.6 |
| S_F (aN/√Hz) | 19.5 | 17.1 | 31.7 | 34.6 | 36.6 | 51.7 | 51.7 |

s symmetric, t "torsional" (a degenerate pair in the model, split in the measurement), a antisymmetric: nine
modes, reproduced "to within 1% of the observed values". The mode shapes are drawn in Fig. 2b. For s1,
τ_m = 350 ± 15 s and Q_m = (45 ± 2)×10⁶. m_eff carries a systematic error of about 10% (thickness and density).
Fibre interferometer, below 10⁻⁶ torr, room temperature.

A second device with the same lateral dimensions but 44 nm thick (Fig. 3): 41.4 kHz, m_eff = 2.3 ng, τ_m = 285 s,
so Q = 37×10⁶ [derived].

**Material and model (SIM, Sec. I and the caption of Fig. 2).** Finite elements: "the volume of the released nitride in
the thin membrane limit", with "perfectly-clamped boundary conditions along the outer edges of the overhanging
nitride". ρ = 2700 kg/m³, E = 250 GPa, ν = 0.23, "internal stress 0.95 GPa" (the film is "nominally ∼1 GPa").
**Not said:** whether 0.95 GPa is the biaxial stress of the film before a static release or the stress put
directly on the released shape. It is the one value set to match the frequencies. No Q is simulated, but for one
remark: an optical trap at 100 kHz would raise Q_m about 2.5 times.

**Q against geometry.** "we find larger Q_m for longer tethers": 5×10⁶ at w = 375 µm to 45×10⁶ at 3 mm (Table I).
Overhanging nitride is "a known source of mechanical dissipation", so the KOH etch is the shortest that opens the
window. No Q_int is given.

**For us.** Seven frequencies, simulated and measured within 1%, with effective masses: a test of the release from
one film stress and of out-of-plane modes of three symmetries, among them a degenerate pair. The geometry needs our
reconstruction of the fillets, and the stress needs a choice: run 0.95 GPa as film stress and as tether stress and
see which gives 40.8 kHz. The simulated column is the stricter target (the same idealisation as ours). The measured
Q gives a dilution factor only with an assumed Q_int.

**Run (17 November 2026).** On the thin-film model, with the fillets and the reading of w and of the stress
as above (VALIDATION.md,
[Reinhardt 2016 trampoline](../../validation/record/stressed-strings-and-films.md#reinhardt-2016-trampoline)): the seven modes of the 3 mm device 0.5 to
0.7% above the paper's simulation, the effective masses as measured. The paper sets the stress ("we set its internal
stress to 0.95 GPa"), so it is a fitted value; unreleased it would put the modes 12 to 18% high.

### Shin et al., Adv. Mater. 34, 2106248 (2022), [doi 10.1002/adma.202106248](https://doi.org/10.1002/adma.202106248), [arXiv 2108.04809v2](https://arxiv.org/abs/2108.04809v2)

**Geometry (DESIGN, Fig. 2, Fig. 4B–C, Fig. S9).** A web inside a regular polygon with N_r corners, L = 3 mm from
corner to corner ("a diagonal size of 3 mm").
- Radial beams: N_r straight beams from the centre to the corners. Width d_i = 1 µm from the centre to the inner
  ring, d between the two rings, d_o = 4 µm from the outer ring to the frame.
- Lateral beams: two rings, each of N_r **straight** beams between neighbouring radial beams (chords, not arcs).
  The inner ring has width w1 and meets the radial beams at the distance l1 from the centre, the outer ring width
  w2 at l2. l1 and l2 are measured along a radial beam (Fig. 2, Fig. 4B).
- Frame: a strip of width w_oh = 2 µm along the sides of the polygon ("half the maximum beam width"), the overhang
  that the release leaves, fixed on its outer edge.
- Fillets of radius 1 µm at "every corner at the junction of lateral and radial beams"; Fig. 4 also rounds the
  corners where the radial beam meets the frame.
- Thickness t = 50 nm.
- Design space: N_r even, 4 to 16; 1 µm ≤ d, w1, w2 ≤ 4 µm; 0 < l1 < l2 < 1.5 mm; the rings at least 8 µm apart.
- Not said: whether L runs to the fixed edge or to the inner edge of the overhang, and whether l1 and l2 run to the
  crossing of the centre lines (the arrows of Fig. 4B end at the corner of the junction that faces the centre).
  Both are 1 to 2 µm in more than a millimetre.

**The optimised design (Table I; "Initial seed D" of Table S1).** N_r = 4, d = 1.05 µm, w1 = 1 µm, w2 = 2.46 µm,
l1 = 1.21 mm, l2 = 1.48 mm. So a square of side 2.121 mm with four radial beams along its diagonals, an inner
ring of four beams of 1.711 mm and an outer ring of four beams of 2.093 mm whose centre lines lie 14 µm inside the
sides of the square [derived]. The SEM (Fig. 6A, 500 µm bar) agrees: side about 2.09 mm, inner ring about 1.68 mm
[fig]. **Inconsistent in the text:** "the w2 was optimized at 1 µm which represents the minimum limit"; by Tables I
and S1 that is w1, and w2 = 2.46 µm.

**All tabulated designs (SIM, Tables S1 and S2; L = 3 mm, t = 50 nm).**

| Design | N_r | d (µm) | w1 (µm) | w2 (µm) | l1 (mm) | l2 (mm) | f_m (kHz) | Q_m | S_F (aN/√Hz) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Initial seed A | 4 | 1.01 | 1.00 | 2.00 | 1.14 | 1.48 | 141 | 1.75×10⁹ | 2.1 |
| Initial seed B | 4 | 1.20 | 1.03 | 3.59 | 1.15 | 1.45 | 142 | 1.60×10⁹ | 2.2 |
| Initial seed C | 4 | 1.16 | 1.11 | 3.30 | 1.09 | 1.46 | 145 | 1.56×10⁹ | 2.3 |
| Initial seed D (main text) | 4 | 1.05 | 1.00 | 2.46 | 1.21 | 1.48 | 135 | 1.75×10⁹ | 2.1 |
| Design A | 6 | 1.23 | 3.95 | 3.68 | 0.35 | 1.48 | 63.3 | 45.3×10⁶ | 15.9 |
| Design B | 12 | 3.18 | 2.89 | 3.96 | 0.01 | 1.40 | 451.5 | 55.4×10⁶ | 60.8 |

Seeds A to D are four runs of the same optimisation from different random starts; all end in the same mechanism.
Design A maximises the Q of the fundamental mode, Design B the Q of a mode with the largest displacement at the
centre.

**Material.** E = 250 GPa, ν = 0.23, ρ = 3100 kg/m³. Stress 1.07 GPa, worded three ways: "an initial released
stress of 1.07 GPa based on measurements" (main text), "58 nm thick high-stress (1.07 GPa) Si3N4" as deposited
(Methods), and in the model "initial in-plane forces ([N/m]) as 1.07 GPa · 50 nm", followed by a static step. So
1.07 GPa is the stress of the film before release, taken as isotropic in the plane [our reading]. Intrinsic
Q_0 ≈ 6900 · t / 100 nm: 3450 at 50 nm [derived]. The film is 58 nm as deposited and "expected to be 50 nm" at the
end.

**Model (SIM, SI "Finite element simulation model of the spiderweb design").** Plate elements, Mindlin
theory, linear elastic material (the main text says "shell elements").
- One sector of the web, 1/N_r of it, cut along the centre lines of two neighbouring radial beams (Fig. S9: half
  the radial beam, d_o/2 and d/2, on each cut). On the cuts continuity in the static step, and continuity or
  antiperiodicity in the eigenvalue step, which is why N_r is even.
- Fixed on the outer edge of the overhang.
- Two steps, both with geometric nonlinearity: a stationary release of the in-plane force, then the
  eigenfrequencies, up to a hundred between 100 Hz and 1 MHz.
- Mesh: 4 to 6 elements across a beam, about twice as fine at the joints, mirrored between the halves of the sector.
- Q_m of every out-of-plane mode from Eq. 1; the highest is the score of the design. 10 to 30 minutes on 20 cores.

**Dilution (Eq. 1–3, as printed).**

      Q_m / Q_0 = [12 (1 − ν²) / (E t²)] ∫ α dS / ∫ β dS
      α = σ_xx u_z,x² + σ_yy u_z,y² + 2 σ_xy u_z,x u_z,y
      β = u_z,xx² + u_z,yy² + 2 ν u_z,xx u_z,yy + 2 (1 − ν) u_z,xy²

σ is the stress after the static step and u_z the mode. This is W_tension / W_bending of a Kirchhoff plate
(Eq. S6–S8), without the "1 +" of our D_Q.

**SIM and MEAS, the optimised design.**

| Mode | f (kHz) | Q | Source |
| --- | --- | --- | --- |
| Optimised, SIM | 134.9 (135 in Table S1) | "above 1.75 billion", 1.75×10⁹ | main text, Table S1 |
| Optimised, MEAS | 133.6 | 1824×10⁶ ("1.8 billion" in the text) | Fig. 6D |
| Fundamental, MEAS | 81.8 | 28×10⁶ | Fig. 6D |
| Fundamental, SIM | about 82.6 [fig] | about 1.9×10⁷ [fig] | Fig. 6B |

- With Q_0 = 3450: D_Q = 5.1×10⁵ (SIM) and 5.3×10⁵ (MEAS) for the optimised mode, 8.1×10³ (MEAS) and about
  5.5×10³ (SIM) for the fundamental [derived].
- The optimised mode: the beams of the inner ring move out of the plane, the radial beams twist, the centre and
  the frame stay still (Fig. 4; in Fig. 6C the 133.6 kHz peak is absent at the centre).
- Shares of the loss (Fig. 4A): torsion of the radial beams outside the inner ring about 55%, inside it about 15%,
  bending and torsion of the inner lateral beams about 30%. "simulations without the outer lateral beams also gave
  a similar quality factor".
- Other modes: "the simulated out-of-plane vibration mode frequencies agrees with experiments to around 1%",
  shown only as Q against frequency (Fig. 6B). Read off [fig], MEAS then SIM, kHz and Q, to about 0.5 kHz and
  20%: 113.5, 7×10⁶ and 114.8, 5×10⁶; 116.5, 2.5×10⁷ and 117.8, 1.7×10⁷; 167.3, 1.4×10⁷ and 168.8, 1.0×10⁷;
  175.4, 1.3×10⁷ and 177.7, 1.0×10⁷. Around 120 kHz three measured points (119.9, 120.6, 121.4 kHz; 0.9, 2.2 and
  3.9×10⁷) and three simulated (121.4, 122.3, 122.7 kHz; 1.3×10⁷, 2.4×10⁷, 1.25×10⁸) that cannot be paired.
- Ringdown at 4.0×10⁻⁹ hPa, room temperature; the same decay at 5 to 500 µW of probe light (Fig. S8).

**Trends (SIM, plots only).** Thickness: the Q of the optimised design is highest near 50 nm and falls sharply
below 40 nm (Fig. S3B). Size: Q ∝ L² and f ∝ 1/L for L = 100 µm to 10 mm (Fig. S4).

**Reference structure: the uniform beam (Fig. 1B, Eq. S1, S2).** 3 mm long, 50 nm thick, "1.07 GPa initial stress":
f_n = (n / 2L) √(σ/ρ) √(1 + n²π²λ²), Q_n ≈ Q_0 / (2λ + π²n²λ²), λ = (t/L) √(E / (12σ)). With σ = 1.07 GPa:
λ = 7.35×10⁻⁵, f_1 = 97.9 kHz, D_Q,1 = 6.8×10³, Q_1 = 2.3×10⁷ [derived]; the text's "1 MHz, which is the tenth
mode frequency" agrees. Here 1.07 GPa is the stress of the beam itself, without 1 − ν.

**For us.** The most complete of the three. Every length and width is a number, the paper's model is a plate model
with our two steps and our energy ratio, and one mode has simulated and measured f and Q that agree (134.9 against
133.6 kHz, 1.75 against 1.82×10⁹).
- Targets: f and D_Q ≈ 5×10⁵ of the optimised mode, which depends on the mesh and the fillets at the joints, and
  the fundamental (81.8 kHz, D_Q ≈ 8×10³) as the ordinary clamp-limited case.
- Model the whole web, or one quarter with the paper's periodic conditions.
- The five other designs of Tables S1 and S2 have simulated f and Q only.

**Run (17 November 2026).** On the thin-film model (VALIDATION.md,
[Shin 2022 spiderweb](../../validation/record/stressed-strings-and-films.md#shin-2022-spiderweb)): the optimised
mode at 135.49 kHz with D_Q = 3.81×10⁵ (Q = 1.31×10⁹), converged, against the paper's 134.9 kHz and 1.75×10⁹;
the fundamental at 83.29 kHz with D_Q = 5.3×10³; the seven other modes of Fig. 6B within 0.9% in f and 13% in Q.
The dilution follows the fillets (0.5 to 2 µm: 4.2 to 3.3×10⁵), which this model puts at every corner of
every opening. As a Mindlin plate the web gives the same dilution (3.83×10⁵). Against the measured Q, our
dilution factors put all six modes that have one at 0.66 to 0.76 of it with Q_0 = 3450, so one intrinsic Q of
about 4,800 explains them all; with the paper's simulation the optimised mode alone needs 3,600.

### Bereyhi et al., Nat. Commun. 13, 3097 (2022), [doi 10.1038/s41467-022-30586-z](https://doi.org/10.1038/s41467-022-30586-z), [arXiv 2103.09785v3](https://arxiv.org/abs/2103.09785v3)

The arXiv PDF holds the main text, Methods and Fig. 5–11. It points to an SI ("see SI") that is not in it.

**Material (Methods).** Si3N4, h = 20 nm, LPCVD on (100) silicon. ρ = 3100 kg/m³, E = 250 GPa, ν = 0.23,
σ_dep = 1.03 GPa, Q_int = 2600 (Fig. 6b: Q_int = 1.3×10⁴ · h / 100 nm). **Inconsistent:** the main text has
σ_dep = 1.0 GPa; the Methods and Fig. 6a have 1.03 GPa, fitted to uniform beams.

**Uniform beams (MEAS, Fig. 6, plots).** Doubly clamped, 20 nm thick, l = 500 to 2750 µm in steps of 250 µm
[fig]; the width is not given. Fitted with Ω_0/2π = (1/2l) √(σ_dep (1 − ν) / ρ) and Q = Q_int / (2λ),
λ = (h/l) √(E / (12 σ_dep (1 − ν))).
- [derived] 505.8, 337.2, 252.9, 202.3, 168.6 kHz for l = 500 … 1500 µm; the plotted points sit on these (507 kHz
  at 500 µm [fig]). Q = 12.7×10⁶ at l = 1 mm; the plot has 12.4×10⁶ [fig].
- The measured Q follows Q_int / (2λ) up to 1.5 mm and stays near 2.2×10⁷ for longer beams [fig], "due to an
  unknown mechanism".
- **Inconsistent:** Eq. 5 prints λ = (h/l) √(σ / (12E)), σ and E interchanged against the expression above (two
  paragraphs later in the Methods) and against Fedorov 2019.

**Formulas.** Eq. 1: γ′ = γ cos θ, the slope of the mode after a junction. Eq. 3: Q = D_Q Q_int. Eq. 4:
D_Q = 1 / (αλ + βλ²), α the boundary and β the distributed loss coefficient. Eq. 6: uniform beam,
D_Q = 1 / (2λ + (πnλ)²). D_Q is "the ratio of geometrically nonlinear (tension) and linear (bending and torsional)
elastic energies". The D_Q of a tree is not written out here: it is in their reference [9], Fedorov et al., PRL 124,
025502 (2020).

**Binary-tree beams, the construction (DESIGN, main text, Fig. 1a, d).** Two trees joined at their 0th-generation
segment, of length 2 l0. Every segment ends in a junction with two segments of the next generation, each at the
angle θ from the continuation of its parent. Generation k has length l0 r_l^k and 1 / (2 cos θ) times the width of
generation k − 1; the segments of generation N end on clamps.
- The width rule is the balance of forces at a junction at equal stress: w_k = 2 w_(k+1) cos θ. The junctions then
  do not move at release ("stress-preserving").
- "the stress along all segments is equal to the film deposition stress". The frequencies below follow with
  σ_dep (1 − ν) = 0.793 GPa in the segments [derived], the value of the paper's own uniform beams.
- Fabricated (Fig. 2): 2 l0 = 360 µm to 4 mm, total extent up to 5.5 mm, θ = 75° to 83°, r_l = 0.45 to 0.67,
  N = 1 to 3. The device of Fig. 3 has N = 4 and θ = 60°.
- Clamps: pads on silicon pillars, turned to the slow-etching planes so that no overhang forms; the last segments
  then do not meet their pad at 90°. The models assume ideal clamps.

**Devices with numbers.**

| Device | N | θ | r_l | l0 (mm) | Widths | Generations 1 … N (mm) [derived] |
| --- | --- | --- | --- | --- | --- | --- |
| 1 (Fig. 2d, top) | 3 | 78° | 0.65 | 0.7 | not given; × 2.40 per generation [derived] | 0.455, 0.296, 0.192 |
| 2 (Fig. 2d, bottom) | 3 | 83° | 0.45 | 1 | not given; × 4.10 per generation [derived] | 0.450, 0.203, 0.091 |
| 3 (Fig. 3) | 4 | 60° | 0.6 | not printed; 1.0 (the mask, below) | 2 µm, all segments | 0.600, 0.360, 0.216, 0.130 |

The only picture of a width for devices 1 and 2 is the inset of Fig. 2a (a junction, tilted SEM, 4 µm bar): a
parent of about 2.5 µm and children of about 7 µm [fig, rough].

**SIM and MEAS, devices 1 and 2 (Fig. 2d, only as a plot).** Read off [fig], to about 2 kHz and 15% in Q; the
pairing of measured and simulated points by frequency is ours.

| Device 1 | | | | | | | |
| --- | --- | --- | --- | --- | --- | --- | --- |
| f SIM (kHz) | 154 | 230 | 270 | 373 | 425 | 451 | 573 |
| Q SIM | 4.8×10⁸ | 1.2×10⁸ | 9.6×10⁷ | 5.7×10⁷ | 2.5×10⁷ | 3.4×10⁷ | 6.3×10⁷ |
| f MEAS (kHz) | 152 | 226 | 265 | – | 415 | – | 569 |
| Q MEAS | 5.2×10⁸ | 1.1×10⁸ | 6.0×10⁷ | – | 2.3×10⁷ | – | 1.0×10⁷ |
| f string network (kHz) [derived] | 146.5 | 218.2 | 256.9 | 354.9 | 403.6 | 428.3 | 546.0 |

| Device 2 | | | | | |
| --- | --- | --- | --- | --- | --- |
| f SIM (kHz) | 117 | 217 | 260 | 293 | 385 |
| Q SIM | 2.0×10⁹ | 5.8×10⁸ | 3.0×10⁸ | 3.8×10⁸ | 7.3×10⁸ |
| f MEAS (kHz) | 117 | 217 | 259 | 292 | 384 |
| Q MEAS | 5.1×10⁸ | 4.2×10⁸ | 3.9×10⁸ | 2.2×10⁸ | 2.3×10⁸ |
| f string network (kHz) [derived] | 118.2 | 219.1 | 260.8 | 295.8 | 388.8 |

The string network [derived] is our check of the geometry: every segment a string at 0.793 GPa with tension and
mass in proportion to its width, no bending, clamped at the ends of the last generation; its frequencies do not
depend on the 0th-generation width.
- Device 2: the five plotted modes within about 1%.
- Device 1: all seven plotted modes are 5% above the network, by one factor (1.05): as if l0 were 0.665 mm and
  "0.7 mm" rounded. The network also has pairs at 345.0 and 567.2 kHz that the plot does not show.

**SIM and MEAS, device 3 (main text, Fig. 3).** MEAS: Ω_m/2π = 82 kHz, Q = 2.8×10⁸ at room temperature, "in good
agreement with the theoretical prediction of Ω_m/2π = 82.5 kHz and Q = 3.0×10⁸" (D_Q = 1.15×10⁵ [derived]).
- Thermal spectra on the 0th and 1st generation (Fig. 3d): peaks at about 81.7, 134.4, 178.1, 229.4, 241.3 and
  290.9 kHz [fig]; the one "around 230 kHz" is absent on the 0th generation, so localised in the branches.
- String network with l0 = 1.0 mm: 82.1, 134.5, 178.2, 228.9 (a pair), 241.4, 290.6 kHz [derived]: all six peaks
  within 0.5%. So l0 = 1.0 mm, although it is not printed.
- The dark-field image (Fig. 3a, 250 µm bar) shows generations 1 to 4 of about 0.60, 0.36, 0.21 and 0.13 mm, as
  l0 = 1 mm gives, but a central segment of only 1.2 mm [fig]. A 1.2 mm centre would give 102.6 kHz [derived], not
  82.5: the stitched image seems shortened in the middle. Take 2 l0 = 2 mm and check it against the mask.
- Mode count below a frequency: ∝ ω^1.63 measured, ω^1.65 simulated (out-of-plane modes only).

**MEAS, the best values.** Fig. 2f: 110 kHz, Q = 7.8×10⁸ at room temperature (Γ_m/2π = 140 µHz); which device is
not said. Room-temperature Q > 5×10⁸ "consistently". At 6 K: Q = 1.1×10⁹, effective mass 38 pg, 90 zN/√Hz; the
abstract has "as high as 10⁹ at 107 kHz" and 740 zN/√Hz at room temperature. Three generations give about 30
times the Q of a uniform beam of the same frequency. Devices at 57 kHz: "more than ten times lower than the
predicted values". The Methods say D_Q "is as high as 2·10⁵"; 7.8×10⁸ / 2600 = 3.0×10⁵ [derived].

**Model.** "our resonators are modeled as plates and the ratios of the energies are evaluated as described in the SI
of Ref. [27]" (Yu, Purdy & Regal 2012), or the quasi-one-dimensional models of their reference [9] and of Fedorov
2019 "whenever they agree well with full simulations". The software is not named. For the trees the static stress
is that of the stress-preserving design; a static finite-element stress field is shown only for a trampoline
(Fig. 8b). The curve of Fig. 1g and Fig. 5 is the 1D model for N = 5, r_l = 0.45, θ = 81°, l0 = 100 µm to 3 mm.

**Trampolines (Fig. 4): only as pictures.** Two designs: branching tethers (two orthogonal binary trees and a pad),
and the "steering wheel" (half of the segments joined pairwise at the second generation; a square frame of about
2.2 mm in Fig. 4b). Pad 35 to 85 µm, lateral extent 0.5 to 2 mm; "the junctions are not exactly self-similar, and
the width profiles of their segments are fine-tuned": no numbers. MEAS: Q = 2.3×10⁸ at 100 kHz and 1.7×10⁷ at
470 kHz; with a pad of about 35 µm, 260 pg and 3.7 aN/√Hz. Measured and predicted Q in Fig. 4g, a plot.

**Buckling (Methods, Fig. 8).** None in the tree beams; frequent in trampolines "with non-optimized designs".
Fig. 8a: a steering wheel wrinkled in the branch that joins it to the frame. In the simulated static stress of
that structure the smaller principal stress there "dips to ≈ −30 MPa", compression across the branch (contours at
−10 MPa in Fig. 8b). "The dissipation dilution in buckled resonators is severely degraded." Their remedies:
stress-preserving junctions, tapering wide segments so that the transverse stress stays above zero, thicker films.
Also seen: a static twist of the outermost segments of a trampoline, between about −1° and +2° along a path of
800 µm (Fig. 8c) [fig].

**Data.** Reference [48]: "Data available on zenodo.org, DOI: 10.5281/zenodo.5873961", announced as "measurement
data and lithographic masks used for microfabrication".

**The data set (opened 17 November 2026).** One archive of 1.3 GB, 1238 files (CC BY 4.0), read through range
requests: only its listing, the three masks and the small files named here were fetched (8 MB).
- Folders: `GDS masks`, `Mode density`, `Q survey - nanobeams` (910 files, ringdowns per chip),
  `Q survey - membranes`, `Q vs mode number`, `Qint and stress measurement`, `Cryogenic ringdown`,
  `Trampoline antidamping`, `Trampoline spectrum`.
- Masks: `ABe_FR13_20201122.gds`, `MJB_FR14_20201125.gds`, `MJB_FR14_20201127.gds`: whole wafers, flattened into one
  cell, in µm. Layer 14 is the beams, one or two polygons per device; layer 12 the pads; layer 0 lettering drawn
  as polygons; layer 10 marks.
- `Mode density/2020-12-10 FR14_Chip10_ModeDensity (with the objective)/`: the spectra of device 3, named
  `N4_Theta60_L0_1000um`, and the authors' simulated table for it (below). A second device,
  `N4_Theta60_L0_700um` (chip 06), has its spectra and table too.

**Device 3 on the mask (DESIGN, `MJB_FR14_20201127.gds`, centre at (15000, 26500) µm; three copies).** One polygon
of 154 vertices, 3825.2 × 2288.3 µm:
- Central segment 2 l0 = 2000 µm, so **l0 = 1000 µm**; then 600, 360, 216 and 129.6 µm: r_l = 0.6, N = 4. All at
  0°, 60° or 120°: θ = 60°. Every segment 2.000 µm wide. 32 tips.
- **The junctions have sharp corners**: the outline has no vertices but those of the mitred corners (edges of
  2.31 µm = 2 / sin 60°). Any rounding is the lithography's.
- **The clamps**: each tip runs 15.0 µm onto a pad; the last generation is 129.6 µm up to the pad's edge. The pads
  are squares of 250 µm (some merged into larger blocks).
- So the stitched image of Fig. 3a is shortened in the middle, as supposed above.
- Beside it on the mask, centre at (15000, 23000) µm: the same tree with a fifth generation of 77.8 µm (64 tips,
  two polygons of 159 vertices). Other four-generation trees 2 µm wide on this wafer: 2 l0 = 1400 µm (six
  copies; presumably the l0 = 700 µm device of the data set) and 1000 µm (twelve); their angles were not
  measured. A five-generation tree with 2 l0 = 2600 µm at 60° (three copies), and families 0.2 to 1 µm wide.

**SIM, device 3 (the data set, `N4_Theta_60_L0_1000um_Eigenfrequencies.txt`).** The authors' model
of 15 December 2020: 300 modes from 80.78 kHz to 2.17 MHz, each with its frequency, whether it
moves out of plane or in plane, and m_eff in pg. Below 300 kHz:

| | f (kHz) | m_eff (pg) |
| --- | --- | --- |
| out of plane | 80.78 | 226.7 |
| | 127.59 | 41.3 |
| | 132.34 | 383.9 |
| | 175.31 | 565.0 |
| | 225.25 (a pair) | 431.0 |
| | 237.48 | 243.2 |
| | 255.17 | 41.3 |
| | 285.94 | 441.3 |
| in plane | 124.44, 248.90 | |

- The six measured peaks of Fig. 3d [fig] are 1.1 to 1.8% above the six of these with the larger masses (80.78,
  132.34, 175.31, 225.25, 237.48, 285.94 kHz) [derived]. The string network above, at 1.03 GPa, is 1.5% above them
  too: the table is most likely at σ_dep = 1.0 GPa, the value of the main text [derived]. The printed prediction,
  82.5 kHz, is not in this table.
- The two modes of 41.3 pg (127.59 and 255.17 kHz) are not among the measured peaks; their small mass suggests a
  beam twisting about its axis [our reading].
- The stress and the material constants of the model are not in the file. No Q in it.
- The same for the device with l0 = 700 µm: 414 modes from 121.80 kHz; out of plane below 300 kHz at 121.80
  (144.1 pg), 182.42 (28.9), 206.64 (231.2) and 273.09 kHz (304.3).

**For us.**
- Uniform beams, l ≤ 1.5 mm: the release to σ_dep (1 − ν) and the clamp-limited D_Q = 1 / (2λ) at 20 nm.
- Device 3 is the best-specified tree: all widths 2 µm, six measured frequencies, and one printed pair of predicted
  and measured f and Q. The release must leave σ_dep (1 − ν) in every segment and the junctions in place: a direct
  test of the plane-stress release on a branched film. Target D_Q = 1.15×10⁵.
- Devices 1 and 2: the frequencies need no width, the Q does (torsion of the wide outer segments).
- Device 3 is now complete from the mask: l0, the sharp junctions, the pads. Its reference is the authors' simulated
  table (nine out-of-plane frequencies below 300 kHz with their effective masses) beside the six measured peaks
  and the printed Q.
- **Run (17 November 2026)** on the thin-film model (VALIDATION.md,
  [Bereyhi 2022 tree](../../validation/record/stressed-strings-and-films.md#bereyhi-2022-tree)): all nine modes of
  the table, 0.30% above it at 1.0 GPa; the effective masses equal to four digits for six of them (the 175 kHz
  mode has 295.1 pg for the table's 565.0); 794.7 MPa in every segment after the release; the fundamental at
  82.23 kHz with D_Q = 1.128×10⁵, Q = 2.93×10⁸.
- Still to read off the masks: the widths of devices 1 and 2 (FR13 or an earlier wafer, not identified yet) and
  the trampolines. The ringdown files of the Q survey would give measured Q per device and mode.

## Part 5. Photothermal forces, heat and thermo-optics

Read on 23 November 2026 for the photothermal work: three papers with their supplements and data sets, read
with `pdftotext`. Where a value was recomputed from a data set, the script that does it is named (in `validation/photothermal/`; the one for Jansen 2026, which reads the group's
earlier table, is not included).

Notation: f_pt is the photothermal force per intracavity photon on a mechanical mode,
in the same normalization as the radiation-pressure force per photon ħG_x; κ_abs is the absorption rate; τ_k, Λ_k,
R_th,k and G_θ,k are the time, the thermoelastic coupling, the thermal resistance and the thermo-optic coupling of
thermal mode k. Quantities per photon scale with κ_abs. τ_k, R_th, the ratios Im/Re and the shifts per absorbed watt
do not.

### Primo et al., APL Photonics 6, 086101 (2021), [doi 10.1063/5.0055201](https://doi.org/10.1063/5.0055201), with SI; data [Zenodo 5076558](https://zenodo.org/records/5076558)

A GaAs microdisk on an Al₀.₇Ga₀.₃As pedestal. The model is 2D axisymmetric (the model file
in `Fig2.zip`), with a travelling-wave whispering-gallery mode as the heat source, so the heat is axisymmetric.

**Geometry (DESIGN, p. 086101-3 and the model file).** R = 6 µm, t = 250 nm GaAs; pedestal 2 µm tall, R_ped = 0.75 µm
(text), its outline an arc from the isotropic undercut (`rUnder` = 9.25 µm in the file; the exact outline is only in
the model's geometry); a 50 µm Si substrate with PMLs, T fixed at its bottom.

**Materials (the model file).**
- GaAs: ρ = 5317.6 kg/m³, c_p = 330 J/(kg K), k = 55 W/(m K), α = 5.7×10⁻⁶ K⁻¹, dn/dT = 2.5×10⁻⁴ K⁻¹, isotropic
  with Lamé λ = 53.5 GPa, μ = 32.25 GPa.
- Al₀.₇Ga₀.₃As: ρ = 4224 kg/m³, c_p = 414 J/(kg K), k = 28.12 W/(m K), α = 5.36×10⁻⁶ K⁻¹, λ = 96.42 GPa,
  μ = 30.44 GPa.
- Si substrate: the room-temperature values of the software's library.

**Lumped parameters (`Fig_2_plot_data.ipynb`).** κ_i = 9×10⁹ s⁻¹ and κ_e = 3×10⁹ s⁻¹, so κ/2π = 1.91 GHz (the text
gives κ/2π = 1.93 GHz and κ_e/2π = 0.48 GHz, p. 086101-4); κ_abs = 0.673698 κ_i, so κ_abs/2π = 965 MHz ("1 GHz" in
the text); ω_l/2π = 193 THz; 4×10¹⁴ photons/s in (51 µW). The sums run over the first 200 of 380 thermal modes.

**Forces (SIM [derived], `validation/photothermal/extract_primo2021.py`, from `Fig2/Thermal_mode_analysis_{1st,2nd,3rd}.txt` and
`RP_1st.txt`).** These are the bars of Fig. 2a.

| f_pt per photon (κ_abs/2π = 965 MHz) | 230 MHz mode | 604 MHz | 981 MHz |
| --- | --- | --- | --- |
| total | −0.39 + 33.25i fN | +0.02 − 19.92i fN | +0.10 + 16.63i fN |
| volume part | 164.57 − 273.91i fN | −30.03 + 5.71i fN | 9.17 + 17.33i fN |
| surface part | −164.95 + 307.16i fN | 30.05 − 25.62i fN | −9.07 − 0.70i fN |

- 230 MHz mode (`RP_1st.txt`): f = 230.23 MHz, g0/2π = 23.57 kHz, m_eff = 1.092×10⁻¹³ kg, x_zpf = 5.778×10⁻¹⁶ m.
  So ħG_x = 26.92 fN and f_pt/ħG_x = −0.014 + 1.235i.
- Thermal modes of the 230 MHz case: τ₁ = 2.676 µs, τ₂ = 79.4 ns, τ₃ = 35.4 ns. Mode 1: R_th = 5.759×10⁴ K/W,
  Λ = 5.901×10⁻⁶ N/K, G_θ = 8.614×10¹⁰ (s K)⁻¹.
- Im/Re of the contribution of thermal mode k equals Ωτ_k: 3.87×10³, 51.2 and 0.382 for k = 1, 3, 50. The Fig. 2c
  caption gives 4×10³, 50 and 0.47 (SIM, p. 086101-4), from the later model of Fig. 2c.
- Convergence of Im f_pt (230 MHz): mode 1 alone is 2.039× the converged value (the text's "200% error"), 6 modes
  0.975, 40 modes 1.000. The volume part alone: 0.037, 1.504 and 1.031.

**Static check, Fig. 1d (SIM [derived], `Fig1/*.txt`).** Displacement at half the thickness at r = 5 µm, in pm per
kelvin as plotted (how the temperature is normalized is not stated, so compare ratios):
- fully coupled thermoelastic model: u_r = +25.35, u_z = −0.30;
- photothermal force (volume + surface): the same, to 8×10⁻¹¹ of the maximum along the whole line;
- volume force alone: u_r = −5.64, u_z = −1.35. The text: the volume-only deformation is "mostly confined to the
  pedestal region" (p. 086101-3).

**Absorbing layer, Fig. S1 (SIM [derived], `FigS1/Fig_S1_PTh.txt`, a later model with τ₁ = 2.518 µs).** The 230 MHz
force with the heat deposited in a surface layer of thickness d: d = 15 nm −0.53 + 33.28i, 62.5 nm −0.46 + 33.51i,
110 nm −0.41 + 33.70i fN; volume absorption (`Fig_S1_PTh_no_layer.txt`) −0.39 + 33.77i fN. The layer moves Im f_pt
by 1.5% at most (SI §S4).

Context (MEAS, SI Table I): a static thermo-optic shift of 1695 GHz/mW, for the *fabricated* R = 5.1 µm disk.

### Jansen, Kersul and Verhagen, ACS Photonics (2026), [doi 10.1021/acsphotonics.5c03092](https://doi.org/10.1021/acsphotonics.5c03092), with SI

The asymmetric-tether zipper cavity at 30 K, tether position A from −1 to +1.

**The group's earlier models (2025).** Four zips (the group's files, unpublished), with the even YF4 device:
- One eighth of the zipper, symmetry planes x, y and z for both mechanics and heat. T is fixed where the mechanics
  is clamped (`box7`).
- **Si at 30 K** in every model from 18 April 2025 on: k = 23.01 W/(m K) (the Casimir-limit estimate of SI §6),
  c_p = 17.13 J/(kg K), α = −5.33×10⁻⁸ K⁻¹, ρ = 2330 kg/m³. The rest at room temperature: ε = 11.7,
  dn/dT = 1.85×10⁻⁴ K⁻¹, C11/C12 = 166/64 GPa, (p11, p12, p44) = (−0.101, 0.0094, −0.051). Their sources
  are in the group's files (unpublished). Only a model of 10 April 2025 and the 300 K
  revalidation model use room-temperature thermal constants (130 W/(m K), 700 J/(kg K), +2.6×10⁻⁶ K⁻¹).
- Λ_k = α(C11 + 2C12) ∫ T̃_k tr(S^x) dV with T̃_k normalized to its maximum and S^x to the maximum displacement;
  Λ and R_th are multiplied by 8 for the symmetry.
- **Trap:** the R_th expression in the models was off by a factor ε₀; the June files and the Fig. 2f file need
  R_th / ε₀ (the notebooks divide). The `Assy_*` headers of 18 April already say K/W.
- A check against the paper: YA9 even gives g0_MB/2π = −69.7 kHz (`2025-06-09 …/YA9_even.csv`); SI Table S3 lists
  −69.5 kHz.

**Where Fig. 2f and SI Fig. S5 come from.** `0 - YF4_even_assy_var_figure.csv` (the even YF4 model,
18 August 2025), in the figure folders of Fig. 2 and, identical, of Fig. S5 (the group's files, unpublished); the
paper's notebook is
`0 - Fig2.ipynb`. It is a sweep of the tether position on the YF4 geometry, A = −1 … +1 in steps of 0.1, imesh 0.8,
even optical mode, 50 thermal modes. The "A = −1 device" of Fig. S5 is YF4 with its tethers moved, not the
fabricated YA9. `extract_jansen2026.py` (not included) writes the whole table, per A and thermal mode, to
`jansen2026_yf4_thermal_modes.csv`.

**The Fig. 2f recipe (the notebook).**
- κ_abs = κ_i/20 with a hard-coded κ_i/2π = 2.65 GHz, so κ_abs/2π = 132.5 MHz.
- κ_e/2π = 0.45 GHz and κ_i/2π = 3.21 GHz, from the YF4 measurement. P = 30 µW, which cancels per photon.
- G_x from g0_MB + g0_PE at each A. Thermo-optic dressing off. Volume absorption (R_th,vol).
- δΓ_pt at Δ = κ/2 and δΓ_rp at Δ = κ/(2√3), both divided by the photon number at Δ = 0. The caption says κ/(2√3)
  for both.

**Values.**

| Quantity | Recomputed [derived] | Paper | Location |
| --- | --- | --- | --- |
| τ₁, τ₂, τ₄₄ at A = −1 | 490.5 ns, 42.7 ns, 66.1 ps | 491 ns, 42.7 ns, 66.1 ps (SIM) | SI Fig. S5 |
| \|Ωτ_eff\| at A = +1 | 10.10 (Ω/2π = 5.517 MHz, τ_eff = 291 ns) | 10.1, τ_eff = 297 ns (SIM) | main text, discussion of Fig. 2 |
| \|Ωτ_eff\| at A = −1, 0 | 9.58, 3.96 | — | |
| δΓ_pt/2π per photon, A = −1, 0, +1 | −0.639, −0.014, +0.599 Hz (at κ/(2√3): −0.831, −0.019, +0.778) | about ±0.6 Hz (SIM [fig]) | Fig. 2f |
| δΓ_rp/2π per photon | −0.056 at A = ±1; −0.052 to −0.063 over A | plotted ×3 (SIM [fig]) | Fig. 2f |
| \|Im G_pt\| / G_x at A = +1 | 0.063 (A = −1: 0.068) | "∼0.1" | main text, discussion of Fig. 2 |
| PT/RP linewidth ratio at A = +1 | 14 at Δ = κ/(2√3) | "∼20", from (Im G_pt/G_x)(Re Ψ/Im Ψ) | main text, discussion of Fig. 2 |
| δΩ_pt / δΩ_rp | | "∼0.01" | main text |
| mode 4 against mode 1 at A = −1 | | 80× smaller (SIM) | SI Fig. S5 |

- τ_eff = Im f_pt / (Ω Re f_pt). The paper's 297 ns is 10.1 / (2π × 5.4 MHz), a rounded Ω, so compare Ωτ_eff.
- In the file the summed Re and Im of f_pt have opposite signs, so Ωτ_eff is −10.10. The paper quotes the magnitude.
- δΓ_pt is linear in A and crosses zero at A ≈ 0 (−0.014 Hz at A = 0).

**Device values (SI Tables S1–S3).** The fabricated devices; simulated g0 (SIM), the rest MEAS:

| A | gap (nm) | g0/2π even: sim / meas (kHz) | odd: sim / meas (kHz) | Ω_m/2π (MHz) | Γ_m/2π (Hz) |
| --- | --- | --- | --- | --- | --- |
| −1 | 260 | −69.5 / 104.2 ± 2.4 | 38.4 / 19.8 ± 0.4 | 5.767 | 144 ± 4 |
| −0.5 | 175 | −190.1 / 164.1 ± 2.5 | 50.5 / 20.4 ± 2.7 | 5.752 | 160 ± 3 |
| 0 | 200 | −143.7 / 140.1 ± 0.4 | 45.7 / 24.2 ± 0.1 | 5.646 | 140 ± 2 |
| 0.5 | 200 | −132.9 / 128.0 ± 0.9 | 54.5 / 46.7 ± 2.5 | 5.760 | 142 ± 2 |
| 1 | 200 | −134.1 / 120.0 ± 0.4 | 49.8 / 46.0 ± 3.5 | 5.896 | 144 ± 2 |

The optical modes are in SI Table S2 (MEAS), e.g. A = −1 even: 192.027 THz, κ/2π = 3.824 GHz, κ_e/2π = 0.54 GHz.

Context only (MEAS): the normalized slope β_Γ,dyn / (|g0| β_Ω,stat) against A (Fig. 4a) crosses zero at A ≈ 0.5,
not 0. That is a target for surface absorption, not pass/fail.

### Ortiz et al., Phys. Rev. A 109, 023504 (2024), [doi 10.1103/PhysRevA.109.023504](https://doi.org/10.1103/PhysRevA.109.023504), [arXiv 2401.04557](https://arxiv.org/abs/2401.04557); data [Zenodo 10477620](https://zenodo.org/records/10477620)

Static heating of 1D optomechanical crystals: a heat source from the optical mode, a stationary thermal solve, the
thermal deformation and the thermo-optic shift. Silicon (Mercadé 2020 design) and diamond (Burek 2016).

**Silicon geometry (DESIGN, `Heat_Transfer.m`).**
- A beam w = 570 nm, t = 220 nm. At each hole position, a rectangular corrugation (full width hy, length hx along x)
  and a circular hole of radius r. The cavity centre is between two holes. One quarter is drawn in the plane and
  mirrored; the model is halved in z.
- Holes at x = d1/2, then at spacings d2 … d7, then 9 mirror holes at spacing d = 500 nm: 16 per side, the last at
  x = 6962.5 nm. The beam ends at x = ±Length/2, with Length = 2(d1 + … + d6 + 10d) + 6d = 17.3375 µm.

  | cell i | 1 | 2 | 3 | 4 | 5 | 6 | 7 | mirror |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | spacing d_i (nm) | 325 | 331.25 | 343.75 | 362.5 | 387.5 | 418.75 | 456.25 | 500 |
  | r_i | 84.5 | 86.125 | 89.375 | 94.25 | 100.75 | 108.88 | 118.63 | 150 |
  | hx_i | 130 | 132.5 | 137.5 | 145 | 155 | 167.5 | 182.5 | 200 |
  | hy_i (full width) | 1000 | 1017.9 | 1053.6 | 1107.1 | 1178.6 | 1267.9 | 1375 | 1500 |

- The paper's defect cell (a, w, t, r, hx, hy) = (325, 570, 220, 84.5, 130, 215) nm gives hy as the corrugation's
  height beyond the beam: (1000 − 570)/2 = 215 [derived].
- Clamped (u = 0, T fixed) at the two ends, no tethers. Inside an air box with PMLs.

**Heat model (`Heat_Transfer.m`).** Not vacuum:
- Air is a conducting domain (heat transfer in a fluid, k_air(T)).
- A convective flux h = 5 W/(m² K) acts on the outer surfaces; T is fixed at the clamps.
- The source is the resistive loss of the optical mode in Si (σ = 10⁻¹² S/m, so ∝ |E|² in Si), scaled to an
  absorbed power Q₀ that is swept from 0.002 mW.

**Materials (temperature-dependent tables; at 293 K).** k = 150 W/(m K), c_p = 713 J/(kg K), ρ = 2328 kg/m³
(2330 in the parameters), α = 2.62×10⁻⁶ K⁻¹; the material's isotropic E = 131 GPa, ν = 0.27 is **not** what
the solid uses: its D matrix is cubic, (C11, C12, C44) = (166, 64, 80) GPa with [100] along x; n = 3.49 in the
script (3.48 in the paper); (p11, p12, p44) = (−0.094, 0.017, −0.051); ambient 293.15 K.

**Values (`validation/photothermal/extract_ortiz2024.py` fits the points of sheet "Figure 7").**

| Quantity | Paper (SIM) | Fit [derived] | Location |
| --- | --- | --- | --- |
| Si: max deformation per max temperature | 1/(2.59×10¹¹ K/m) = 3.861 pm/K | 3.856 pm/K, zero at 293.1 K (9 points) | p. 023504-5, Fig. 7a |
| Si: optical shift per max temperature | −4.40×10¹⁰ "Hz/K" | −7.025 GHz/K = −4.414×10¹⁰ rad/(s K) (8 points) | p. 023504-5, Fig. 7b |
| Si: uniform-T estimate −(ω/n) dn/dT | −5.93×10¹⁰ "Hz/K" | | p. 023504-5 |
| Si: optical mode | λ = 1570 nm | 182.805 THz at 293.15 K, i.e. 1640 nm | Fig. 7b data |
| Diamond: deformation | 1/(9.07×10¹⁰ K/m) = 11.03 pm/K | 11.01 pm/K (14 points) | Fig. 7a |
| Diamond: optical shift | −3.95×10⁹ "Hz/K" | −3.926×10⁹ rad/(s K) (12 points); the slope rises 37% from 293 to 328 K: a quadratic's tangent at 293.15 K −0.5317 GHz/K = −3.341×10⁹ rad/(s K), −2.599×10⁻⁶ 1/K per unit frequency [derived] | Fig. 7b |
| Diamond: optical mode | λ = 1470 nm | 204.550 THz at 293.15 K, i.e. 1465.6 nm | Fig. 7b data |

- The slopes are angular frequencies: only rad/s per K makes the uniform-T estimate come out. It is ω at 1570 nm
  times dn/dT / n = 1.72×10⁻⁴ / 3.48 K⁻¹, which gives −5.93×10¹⁰ rad/(s K) exactly [derived]: the values of their
  ref. 32 (Wang, Perez-Morelo & Aksyuk, [Microsyst. Nanoeng. 7, 52 (2021)](https://doi.org/10.1038/s41378-021-00281-y)).
- The ratio of the simulated slope to the uniform-T estimate, 0.74, is the mode-weighted temperature over the peak
  temperature. It tests the shape of T, not only G_θ.
- Correction (24 November 2026, after the first runs on a workstation): the eigenvalue solve behind Fig. 7b takes n from the
  table n_iso(T) (40 K 3.453, 150 K 3.461, 298 K 3.481, 398 K 3.499, 498 K 3.523, ...; piecewise cubic), not
  from the polynomial dn/dT = 1.862e-4 + 2.591e-7 (T − 293.15) − 1.49e-10 (T − 293.15)², which only enters the
  script's g_TO. The table's mean slope over the figure's 298.5 to 324.7 K is 1.615e-4 1/K (cubic spline; PCHIP
  1.621e-4) [derived]. With it, ours gives about 0.80 of the uniform-T estimate with the polynomial: most of the
  0.74 is the dn/dT, not the shape of T (ours: mode-weighted / peak T = 0.97).
- First runs on the workstation (24 November 2026, with E = 131 GPa and 1.862e-4): deformation 3.774 pm/K (2.2%), slope
  −5.486e10 rad/(s K), g0 −480 kHz of a 3.843 GHz mode at full (MB −20.2, PE −459.8) and −581 kHz at smoke.
- Rerun on the workstation (24 November 2026, cubic stiffness and 1.615e-4): deformation 3.777 pm/K (2.2%), slope
  −4.760e10 rad/(s K) (8.2%). g0 of the 3.975 GHz mode: |g0| 592.4 kHz at smoke and full (MB 29.6, PE 562.8),
  41% above Table I. The difference is in x_zpf: `Heat_Transfer.m` sets Veff = 4 ∫|u|²/max|u|² over its model,
  which is half the beam (extruded to thickness/2, mirrored in x and y), so its mass is twice the beam's and its
  x_zpf √2 small [derived]. Table I's x_zpf 2.69 fm, ours 3.58 fm (ratio 1.33). Per zero-point amplitude, |g0| /
  x_zpf = 165.5 against 156.1 kHz/fm (6%; MB 8.3 against 8.8, PE 157.3 against 147.6). `ortiz2024` compares that.

**Table I (SIM, p. 023504-6).** The columns are multiplied by √n̄_cav with n̄_cav = 40 400, so g0 = value / 201
[derived]. In kHz:

| Mode | x_zpf (m) | g_PE/2π | g_MB/2π | g_OM/2π | g_Th/2π | g0/2π | g0_Th/2π |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Si 4.01 GHz | 2.69×10⁻¹⁵ | −79 797 | −4 783 | −84 580 | −4 879 | −420 | −24 |
| Si 15.36 MHz | 4.34×10⁻¹⁴ | −82 | 83 150 | 83 068 | −7 872 | 413 | −39 |
| Diamond 5.95 GHz | 6.74×10⁻¹⁶ | 14 874 | 12 462 | 27 336 | −38 | 136 | −0.19 |

- So g0_PE/2π = −397 kHz and g0_MB/2π = −23.8 kHz for the 4.01 GHz mode; the 15.36 MHz mode is almost all moving
  boundary [derived].
- g_Th = x_zpf (∂ω/∂T)(dT/dξ) combines the thermo-optic slope with the size of the *thermal* deformation, so it is
  not a coupling to the mechanical mode. Its 15.36 MHz row is a factor 10 off that formula; the other two rows
  agree. Do not use g_Th.

### Burek et al., Optica 3, 1404 (2016), [doi 10.1364/OPTICA.3.001404](https://doi.org/10.1364/OPTICA.3.001404)

The angle-etched diamond optomechanical crystal, which Ortiz et al. 2024 heat (their Fig. 7, Table I; [Ortiz et
al.](#ortiz-et-al-phys-rev-a-109-023504-2024-doi-101103physreva109023504-arxiv-240104557-data-zenodo-10477620)). Read 15
December 2026 (paper and Supplement).

**Geometry.**
- Triangular cross-section: a mask w = 929 nm wide, etched at θ = 35° (Fig. 1a); as the angle between each side and
  the vertical, the height is (w/2) / tan θ = 663 nm [derived].
- Elliptical holes, (hx, hy) the full axes: mirror cell (a, hx, hy) = (580, 250, 590) nm, defect cell (464, 327, 289)
  nm (Fig. 1 caption). Ortiz's Fig. 2 gives the defect's semi-axes, 163.5 and 144.5 nm.
- Fig. S3a: a(i)/a_mirror = 0.80, 0.80, 0.815, 0.835, 0.865, 0.90, 0.945, then 1, from the centre hole outwards:
  0.8 + 0.2 (i/7)² to 0.01 [derived]. hy falls faster than a quadratic (0.51, 0.53, 0.575, 0.64, 0.73, 0.855 of the
  mirror's), hx peaks at 0.56 [read off].
- Ortiz's Fig. 4a: N_M = 7 mirror, N_T = 6 transition and N_D = 1 defect cell on each side, 27 holes, "a quadratic
  tapering"; the beam ends about half a period after the last hole. Neither paper gives the length or the ends.
- [110] along the beam, [001] normal to the chip (Supplement §1 and §5).

**Values (Burek's simulation, p. 1405).**

| Quantity | Value |
| --- | --- |
| optical mode | 196 THz (1529 nm), radiation-limited Q 7.4×10⁵ |
| flapping mode | 6.18 GHz, x_zpf 3.1 fm, g0/2π 136 kHz (MB 62, PE 74) |
| swelling mode | 9.01 GHz, x_zpf 2.2 fm, g0/2π 234 kHz (MB 50, PE 184) |
| measured | 1529.2 nm, Q 1.76×10⁵; flapping 5.52 GHz, g0/2π 118–123 kHz; swelling 9.45 GHz |

**Ortiz 2024 on this cavity.** Fig. 7: 11.03 pm/K of largest displacement and −3.95×10⁹ rad/(s K) of shift per
kelvin of peak temperature (BENCHMARK_DATA's Ortiz table); their uniform estimate −8.33×10⁹ rad/(s K) at 1470 nm.
Their mode is at 5.95 GHz and 1470 nm, not Burek's. Table I's diamond row is Burek's couplings times √40 400
[derived]. Their diamond's thermal constants, n and dn/dT are not given; their Zenodo record holds only the silicon
model (`Heat_Transfer.m`) and the figures' data.

### Heat along the curves and thermo-optics: Hauer 2019, Eichenfield 2009 (24 November 2026)

Chosen after reading about fifteen papers on thermo-optic effects (the list and the verdicts are at the end). None
gives the whole chain (geometry, R_th, shift per absorbed watt, bistability) for a cold Si nanobeam; these two give
the heat.

**Hauer, Clark, Kim, Doolin & Davis, PRA 99, 053803 (2019), [doi
10.1103/PhysRevA.99.053803](https://doi.org/10.1103/PhysRevA.99.053803), App. E** (`benchmarks/hauer2019.py`). A Si claw
(Fig. 7, Table I: arc R_c 5.26 µm, w₃ 151 nm, θ 92.7°; stem w₂ 177 nm, l₂ 1.53 µm; pad R_d 595 nm; beam w₁ 177 nm, l₁
143 nm; 250 nm thick) heated from 4.2 K by 6 µW, uniform on the inner face of the arc. Constants: Debye C_p (Eq. E2) and
Casimir k = C_p c_s Λ / 3 (Eq. E3), c_s = 5718 m/s, Λ = 1.12 √(w₃ d) = 218 nm. Their FEM: T_f = 43 to 49 K at seven
points along the arc (48 in the arXiv version), τ = 9.5 ± 0.2 ns to 1 - 1/e of the rise, l_eff = 6.24 µm of l_tot 7.06
µm (Eq. E6, with Zener's π²). Not given: how the anchor meets the chip.
- k and C_p both grow as T³, so D = k / C_p is constant and U = ∫ k dT makes the problem linear: the steady state
  has an exact check (Newton vs Kirchhoff: 1.2e-5 at smoke), and τ follows from the thermal modes of the linear
  problem without time stepping (converged: 12.08 ns at the arc's middle with 30, 100 or 300 modes).
- Ours at smoke (8k unknowns, 20 s): T_f 45.2 to 50.7 K, τ 11.7 ns, l_eff 6.92 µm. Both differences point to a path
  to the bath ~10% shorter in their model (τ ∝ l², T⁴ - T₀⁴ ∝ l), which their l_eff/l_tot = 0.88 (ours 0.98) shows
  too: the anchor, which the paper does not show.
- A check of the paper itself: with their k (a = 2.7e-4 W/(m K⁴)), 6 µW through the 177 x 250 nm stem over ~2.9 µm
  gives U ≈ 390 W/m and T ≈ 49 K: consistent.

**Eichenfield, Camacho, Chan, Vahala & Painter, [Nature 459, 550 (2009)](https://doi.org/10.1038/nature08061), SI §V.B-D
and §III** (`validation/photothermal/run_eichenfield2009_thermal.py`, on the zipper of
`validation/prestress/zippers.py`). SiN: κ = 30 W/(m K), c = 0.7 J/(g K), ρ = 3100 kg/m³, α = 3.3e-6 1/K, 1 GPa (§V.C); "the
thermal conductivity of the patterned beams was taken as κ = 50% of the bulk value". The SI's estimate l / (8 t w
κ/2) = 1.15e6 K/W; its FEM: R_th = 1.09e6 K/W and γ_th = 5.26e4 1/s "for temperature at the center"; 80 pm in-plane
displacement at ΔT₀ = 60 K (§III). Not given: where the heat goes in (here: the central period, or a Gaussian of
σ = 2 µm), what γ_th is exactly (here: 1/τ to 1 - 1/e at the hottest point, as Hauer).

| model (24 November 2026, elements 0.12 µm) | R_th / SI FEM | γ_th / SI FEM |
| --- | --- | --- |
| with its holes, κ = 30, heat at the centre / mode-sized | 0.94 / 0.89 | 1.90 / 1.80 |
| solid beams, κ_eff = 15, heat at the centre / mode-sized | 1.11 / 1.05 | 1.12 / 1.06 |

The SI's FEM is the homogenized one: solid beams at half the conductivity keep the heat capacity of the solid, so
their response is twice as slow as the beams with their holes (whose diffusivity is the bulk's). Our estimate with
the SI's formula and our l, t, w: 1.154e6 K/W. The displacement is reported, not compared: u_y of the inner edge
at x = 0 is -298 pm (holes) and -494 pm (solid) when the thermal strain is released on the stress-free beams, and
-177 pm and -227 pm with the geometric stiffness of the released 1 GPa film (release(..., prestress=film), added for
this), against the SI's 80 pm. About 64 pm of it is the beam widening (α ΔT w/2); the rest is bowing, which depends
on the clamping, and the SI's ("an accurate representation of our clamping geometry") is not the Chan pads used here.

### The thermo-optic shift per absorbed watt and the bistability (24 November 2026)

**The shift per absorbed watt, per thermal mode, against other models** (`thermal.thermo_optic.mode_couplings`): G_θ,k
is the shift of the optical mode per kelvin of the largest |T_k| (ω dn/dT / n weighted by ε|E|²); G_θ,k R_th,k is the
static shift per absorbed watt of mode k, independent of how the mode is normalized; their sum over all modes is the
static shift per watt (checked against the direct solve in tests/test_thermal.py to 1e-4).
- **Jansen 2026 at A = -1** (smoke, the comparison per thermal mode of `run_jansen2026_zipper.py`, not included; the material's dn/dT scaled to the models'
  1.85e-4): the sum over 50 modes 2.412e17 rad/(s W) against 2.411e17 of the group's earlier model (1.0003); per mode
  G_θ,k R_th,k to 0.1-0.4% for the first eight. G_θ,k alone to 0.1-0.3%, except modes 2 and 3 (0.82, 0.91): they change
  sign strongly, and "normalized to the maximum" is then the largest value or the largest magnitude.
- **Primo 2021** (smoke, `validation/photothermal/run_primo2021_disk.py`): G_θ,1 = 8.785e10 1/(s K) against 8.614e10 (1.02); R_th,1
  6.45e4 against 5.76e4 K/W (1.12, the cylindrical pedestal, as τ_1); the product 1.14. The sum over 60 modes is
  -927.5 GHz/mW for the standing wave of the wedge (Primo measured 1695 GHz/mW on the fabricated disk).

**Carmon, Yang & Vahala, Opt. Express 12, 4742 (2004), [doi
10.1364/OPEX.12.004742](https://doi.org/10.1364/OPEX.12.004742)** (`benchmarks/carmon2004.py`, in the default tests, 1
s): their lumped model (Eqs. 2-5) mapped onto thermal.thermo_optic (K = 1 W/K, so watts are kelvin). At the stated Q =
5e5 the equilibria at λ_p - λ₀ = +0.56 Å are the roots of Eq. 5 to 1e-4 (0.005, 5.97, 6.11 K) and stable as the text
says (cold and warm stable, middle not). But the text's triplet (0.1, 5.7, 6.3 K) and Fig. 3a do not fit Q = 5e5 ("as in
Fig. 1(b)"): at 6.3 K and Q = 5e5 the pump sits 1.3 half-widths off the resonance, where the cavity absorbs only enough
for 2.7 K, and the warm branch of Fig. 3a rises from -0.4 Å, which needs a half-width of ~0.06 Å. Q = 1.2e5 gives the
triplet to 0.2% (0.096, 5.687, 6.298 K), the window of three equilibria from 0.2525 Å (Fig. 3a, read at 539 px/Å: 0.23)
to 0.665 Å (drawn at 0.625; λ₀ a I_h/K = 0.664 at any Q). The scan of Fig. 1a (Q = 2e7, 46 Å/s, τ = 0.398 ms;
`thermal.thermo_optic.scan`, one thermal time) jumps back at 0.6465 Å (read: ~0.64).

**Schneider et al., Optica 6, 577 (2019), [doi 10.1364/OPTICA.6.000577](https://doi.org/10.1364/OPTICA.6.000577),
Supplement §4** (`validation/photothermal/run_schneider2019_beam.py`): not reproduced. Their FEM R_th = 1.93e3 K/mW for the GaP beam (542 x 300
nm, 11 holes per side read off Fig. 1a, 36 µm free-standing, heat in through the central cross-section, κ = 110 W/(m K),
in air to a 10 µm cylinder at 298 K). Read in the SI on 17 December 2026 (§4, p. 3, Fig. S3, Table S1):
- Finite elements, steady state, "only half the structure", the blue boundaries of Fig. S3 at 298 K;
- air at 1 atm with k, ρ and c_p at the local temperature; no convection or radiation;
- k of Si 130, GaP 110 and SiO2 1.38 W/(m K); R_th is defined by ΔT = R_th P_abs (main text §3B);
- Fig. S3 [fig]: the 10 µm cylinder about the beam, a solid at 298 K about 1.2 µm under the beam (the 1.1 µm of oxide
  removed, §3), and the beam running the cylinder's whole length, about 36 µm by the figure's 10 µm arrow along the
  axis (30 µm by its first dashed line), from the heated face to the far face at 298 K.

Ours without air: 0.573e6 K/W as stated (0.30 of theirs; a 1D estimate 0.50e6 without the holes), 1.08e6 with 36 µm
on each side, 2.15e6 with that and all the power into the half modelled (1.12). With the SI's model and its air:
0.416e6 (18 µm, 0.22) and 0.487e6 (36 µm, 0.25), or 0.831e6 and 0.974e6 with all the power into the half modelled
(0.43, 0.50). The 36 µm model's temperature along the beam is Fig. S3's to 0.01 to 0.06 (read by hue), so that is
their model. The SI's R_th is 1.98 times it, which the SI does not explain [guess: the power halved for the symmetry
once too often]. Their κ_abs = 2π x 0.12 GHz scales as 1/R_th. Not used: the measured dν/dT (-0.00683 THz/K) needs
GaP's dn/dT, which
the paper does not give; the Si devices' (-0.00756, -0.00702 THz/K) need the geometry of Seidler et al., [Opt. Express
21, 32468 (2013)](https://doi.org/10.1364/OE.21.032468).

**The other papers read** (thermo-optic and heat, for later):
- usable for one number each: Schneider et al., [Optica 6, 577 (2019)](https://doi.org/10.1364/OPTICA.6.000577) (GaP and
  Si nanobeams in air: FEM R_th ≈ 1.93e6 K/W with constants and boundaries given, measured dν/dT; hole sizes only in a
  figure); Carmon, Yang & Vahala, [Opt. Express 12, 4742 (2004)](https://doi.org/10.1364/OPEX.12.004742) (the lumped
  thermal triangle; no geometry); Pottier & Bellon, [arXiv:2101.12157](https://arxiv.org/abs/2101.12157) (Si
  cantilevers, k(T), bistability thresholds, data on Zenodo 10.5281/zenodo.4703793; not a cavity); Shakespeare, Kumar &
  Muhonen, [Opt. Express 32, 36824 (2024)](https://doi.org/10.1364/OE.533897) (sliced nanobeam τ, Casimir estimate 13-18
  ns; the layout is the group's); Notomi et al. 2005 (τ ≈ 100 ns); Barclay et al. 2005 (R_th fitted, ~27 K/mW); Camacho
  et al. 2009 (the thermo-optic and the deformation shift apart, per kelvin); Wolters et al., [Nanotechnology 24, 315204
  (2013)](https://doi.org/10.1088/0957-4484/24/31/315204) (GaP n(T) from 5 to 300 K); Navarro-Urrios et al., [J. Appl.
  Phys. 116, 093506 (2014)](https://doi.org/10.1063/1.4894623) (shift per K by FDTD)
- not usable: Woolf 2013, Gil-Santos 2013, Navarro-Urrios 2017, Iadanza 2020 (one fitted parameter, geometry
  incomplete, results only in figures), Perrier 2020, Shankar 2011

### Heat in time: Shayduk & Gaal 2020 (11 December 2026)

The cases of heat in time, their exact solutions and what the benchmarks take from the papers (read with their SI
in December 2026) are in [Part 6](#part-6-heat-in-time-and-nanoparticles). `benchmarks/heat_in_time.py` uses one
paper value:

- **Shayduk & Gaal, J. Appl. Phys. (2020), [doi 10.1063/1.5143717](https://doi.org/10.1063/1.5143717), Eq. 16.** A
  surface flux F/(√π τ) e^{-t²/τ²} on a half-space, d ≫ √(κτ): the face peaks at T_max ≈ 2.15 F / (π √(kρc_p τ)),
  0.54 τ after the pulse's centre. Our quadrature of the exact convolution gives 2.152 and 0.541; the mesh gives
  2.1524 and 0.5413 at smoke. The benchmark compares with 2.15 and 0.54 to 2.5×10⁻³ and 10⁻².

### Not recorded

- Primo's Fig. 3 detuning maps (they follow from the forces above with the lumped formulas) and the exact pedestal
  outline (only in the model's geometry).
- The per-thermal-mode tables of the June 2025 zipper files (`YA9 … YF4_{even,odd}.csv`), beyond the YF4 sweep.
- Shakespeare et al., [Opt. Express 32, 36824 (2024)](https://doi.org/10.1364/OE.533897), a sliced Si nanobeam at 4–70
  K: τ = 21–39 ns from phonon ray tracing. The transport is ballistic, so this is context only, for where a diffusive
  model stops being valid.

## Part 6. Heat in time and nanoparticles

Read on 11 and 12 December 2026 for heat in time and for nanoparticles under light: the
papers with `pdftotext`, their supplements where they have one. Plotted values were read off pages rendered with
`pdftoppm` at 400 dpi: by pixel against the axes' tick marks, or, where a figure codes the value as a colour, by the
nearest colour on its colour bar after fitting the bar's labels. Each reading names its scale (a pixel is so much of
the value), and it is in the benchmark module as a constant of the name given here.

This part has what the benchmarks take from each paper and what each turned out to be (the runs are in VALIDATION.md;
the context-only papers under [Not recorded in Part 6](#not-recorded-in-part-6)). The materials (gold, water,
the substrates, silicon nitride, silicon in the visible) are in [Part
1](#materials-for-heat-in-time-and-nanoparticles-11-december-2026); Shayduk & Gaal's Eq. 16 in [Part
5](#heat-in-time-shayduk--gaal-2020-11-december-2026). Besides the labels at the top: **[colour]**, read off a colour
scale, some tens of K.

### The cases and their sources

The exact answers (the first seven rows, and the exact part of each paper's row) are pass/fail; a paper's own numbers
are context, with a tolerance wide enough to catch a wrong model (`paper_tol` in `references.toml`).

| Case | Module | Exact (pass/fail) | The paper's numbers (context) |
| --- | --- | --- | --- |
| Heated bar in time | `heat_in_time.run_bar` | the series of `heated_bar` | — |
| Half-space under a flux, a Gaussian pulse | `heat_in_time.run_slab`, `run_spot` | Carslaw & Jaeger ch. II; the convolution at the face or the axis | Shayduk & Gaal Eq. 16 ([Part 5](#heat-in-time-shayduk--gaal-2020-11-december-2026)) |
| Sphere in a medium, nanosphere through G | `heat_interfaces.run_spheres` | the Laplace solution along its branch cut; Goldenberg & Tranter's steady forms; Juvé Eq. 6 | Baffou Eqs. 33-34 |
| Metal film on glass, modulated spot | `heat_interfaces.run_stack` | Feldman's recursion (Cahill 2004) | — |
| Hauer's claw in time | `hauer2019.run_transient` | Kirchhoff's transform | τ = 9.5 ns ([Part 5](#heat-along-the-curves-and-thermo-optics-hauer-2019-eichenfield-2009-24-november-2026)) |
| Radiating plate | `radiating_plate.run_radiating` | the separable slowest mode | Piller Eq. 4 (its thin limit) |
| Mie absorption | `mie_absorption` | Bohren & Huffman | Zograf's ε of Si and Au |
| SiN strings | `kanellopulos2025` | the slowest mode, faces radiating | Eq. 3 |
| Gold sphere; rod | `baffou2011`, `ekici2008` | Mie; the monopole; the sphere's Laplace solution and Γ | Baffou Figs. 2, 6, 7e; Hu & Hartland Table 1; Ekici Fig. 10 |
| Si sphere on glass | `zograf2017` | Mie and the monopole over an air substrate | Fig. 6b (text) |
| Si block | `duh2020` | two routes in time; the crossing against direct solves | Figs. 4b and 3e-g [colour] |
| Gold on substrates, CW | `setoura2013` | the half-embedded isothermal sphere: Eq. 1 with Eq. 2's mean k | Table 1, Fig. S13-1 |
| Gold disks and rods, in time | `rouxel2020`, `panais2023`, `panais2024`, `park2012` | the disk or rod on a sink; two routes; Panais 2024's Eq. 1 | Rouxel Fig. 4c, d; Panais 2023 Fig. 3; Panais 2024 Fig. 3; Park Fig. 8a |
| Si sphere on a membrane | `fiedler2025` | the radial law in the film | p. 5672, SI Fig. S9 |

### Exact solutions from the literature

- **Carslaw & Jaeger, Conduction of Heat in Solids, 2nd ed. (1959).** Ch. II: the half-space under a constant flux,
  T = (2F₀/k)√(κt) ierfc(x/2√(κt)), 2F₀√(κt/π)/k at the face (the half-space case; the section number not checked
  in the book). §3.10: the slab with a Robin face, Σ 2Bi²/(β²(β² + Bi² + Bi)) e^{-β²κt/h²}, β tan β = Bi (Rouxel's
  disk on a sink).
- **Goldenberg & Tranter, [Br. J. Appl. Phys. 3, 296 (1952)](https://doi.org/10.1088/0508-3443/3/9/307).** A sphere
  heated uniformly from t = 0 in an infinite medium, perfect contact: the Laplace solution, Eqs. 9-10, and its
  inversions (Eqs. 17, 19, 20; Fig. 2 for K₁ = 2K₂ and K₂/2). Used: the steady limit, A(a² - r²)/(6K₁) + Aa²/(3K₂)
  inside and Aa³/(3K₂r) outside (the sphere in a medium). In time, `spheres.sphere_temperature` inverts the same
  transform along its branch cut, with G.
- **Juvé et al., PRB 80, 195406 (2009), [doi 10.1103/PhysRevB.80.195406](https://doi.org/10.1103/PhysRevB.80.195406),
  Eq. 6** (after Plech et al., [PRB 70, 195423 (2004)](https://doi.org/10.1103/PhysRevB.70.195423), Eq. 3). A sphere
  that conducts without limit, at T₀ at t = 0, cooling through G into a medium: T_p(t) = (2kR²g²T₀/π) ∫₀^∞ u²
  e^{-u²κt/R²} du / {[u²(1 + Rg) - kRg]² + (u³ - kRg u)²}, k = 3c_m/c_p, g = G/Λ_m. Our inversion tends to it to 1e-6
  (the nanosphere).
- **Cahill, [Rev. Sci. Instrum. 75, 5119 (2004)](https://doi.org/10.1063/1.1819431), Eqs. 9 and 14-18.** Feldman's
  recursion for a layered stack in Hankel space, a Gaussian spot modulated at Ω; an interface as a layer of k = G d. Eq.
  11, ΔT₀ = A₀/(2√π w₀ Λ), its single-layer limit (the metal film on glass).
- **Piller et al., [Appl. Phys. Lett. 117, 034101 (2020)](https://doi.org/10.1063/5.0015166), Eq. 4 (SI Eq. 21).** The
  slowest mode of a square plate held on its edge and radiating from both faces, 1/τ = 2π²k/(L²ρc_p) + 8εσT₀³/(ρc_p h):
  the thin limit of the separable mode the radiating plate compares with.
- **Bohren & Huffman, Absorption and Scattering of Light by Small Particles (1983), ch. 4.** Q_ext and Q_sca from a_n,
  b_n (`mie_absorption.mie_efficiencies`), Q_abs their difference (the Mie check, and the exact part of `baffou2011`
  and `zograf2017`).

### Kanellopulos et al., Microsyst. Nanoeng. 11, 28 (2025), [doi 10.1038/s41378-025-00879-6](https://doi.org/10.1038/s41378-025-00879-6), [arXiv 2406.03295](https://arxiv.org/abs/2406.03295)

`kanellopulos2025`. Silicon nitride strings as bolometers.

- **Inputs (Fig. 2 caption, SIM).** ρ = 3000 kg/m³ (DENSITY), c_p = 700 J/(kg K) (HEAT_CAPACITY), k = 3 W/(m K)
  (CONDUCTIVITY; 2.7 for their drums), ε = 0.05 (EMISSIVITY), h = 50 nm (THICKNESS), w = 5 µm (WIDTH), a Gaussian beam
  of waist w₀ = 1 µm at the centre (WAIST), absorptance 0.5%. T₀ is not given: 300 K here (BATH).
- **Their closed form (Eq. 3 with Eqs. 14-15, Table 1).** τ = C/G, C = ρc_p whL, G = 8whk/L + 8wLεσT₀³ for a string
  heated at its centre (4πhk + 4L²εσT₀³ for a drum).
- **Their FEM (Fig. 2d [fig], not read off).** τ from an exponential fitted to a transient: about 0.01 ms at L = 10 µm,
  1 ms at 100 µm, 60 ms at 1 mm, levelling near 200 ms; the radiation limit ρc_p h/(8εσT₀³) is 0.17 s.
- **Found.** The mean temperature of strings 10-100 µm reaches 1 - 1/e of its rise 16-17% before Eq. 3's τ: Eq. 3 is
  lumped, and its 8 is π² in the slowest mode.

### Baffou & Rigneault, PRB 84, 035415 (2011), [doi 10.1103/PhysRevB.84.035415](https://doi.org/10.1103/PhysRevB.84.035415)

`baffou2011`. A gold sphere in water under a femtosecond pulse train and under CW light. Every input is in the
paper.

- **Inputs (Table I).** Gold k = 317 W/(m K), c = 129 J/(kg K), ρ = 19.32×10³ kg/m³; water 0.60, 4187, 1.00×10³
  (`Gold(thermal="baffou2011")`, `Water(thermal="baffou2011")`). The electrons hand their energy to the lattice as
  E₀ e^{-t/τ_e}/(V τ_e), τ_e = 1.7 ps (Eq. 43; TAU_E); E₀ = σ_abs I/f per pulse (Eq. 27); T_cw = σ_abs I (1 + K)/(4π
  k_w R), K = k_w/(gR) (Eqs. 17-19, 9). Eq. 24 is at 520 nm (WAVELENGTH). No surface damping of ε_Au, no source for it.
- **Fig. 2 (SIM; FIG2).** R = 50 nm, I = 0.1 mW/µm², f = 86 MHz: T₀ = 31 °C, T_cw = 9.2 °C.
- **Fig. 6 (SIM [fig]; FIG6).** The centre peaks at 0.92 T₀ at 6.8 ps for 2R = 100 nm and at 0.48 T₀ at 3.2 ps for
  2R = 10 nm.
- **Fig. 7e (SIM; GAMMA_TABLE),** Γ = T_max(R⁺)/T_cw(R⁺) as printed in its table, at R = 5, 10, 15, 20, 30, 40, 50 nm.
  The first row's label is a glyph the text layer does not carry, read as G = ∞:

  | G (MW/(m² K)) | 5 | 10 | 15 | 20 | 30 | 40 | 50 nm |
  | --- | --- | --- | --- | --- | --- | --- | --- |
  | ∞ | 184 | 61 | 30 | 18 | 8.6 | 4.9 | 3.2 |
  | 1500 | 148 | 49 | 25 | 15 | 7.4 | 4.4 | 2.9 |
  | 1000 | 134 | 45 | 23 | 14 | 6.9 | 4.2 | 2.8 |
  | 700 | 120 | 41 | 21 | 13 | 6.4 | 3.9 | 2.6 |
  | 500 | 106 | 36 | 19 | 12 | 5.9 | 3.5 | 2.4 |
  | 400 | 96 | 32 | 17 | 11 | 5.4 | 3.3 | 2.3 |
  | 300 | 75 | 26 | 13 | 8.5 | 4.8 | 3.0 | 2.1 |
  | 250 | 76 | 26 | 13 | 8.5 | 4.5 | 2.8 | 2.0 |
  | 200 | 66 | 23 | 12 | 7.5 | 4.0 | 2.6 | 1.8 |
  | 150 | 56 | 19 | 10 | 6.3 | 3.4 | 2.2 | 1.6 |
  | 100 | 42 | 14 | 7.5 | 4.8 | 2.6 | 1.7 | 1.3 |
  | 50 | 25 | 8.3 | 4.4 | 2.9 | 1.6 | 1.1 | 0.78 |

  (300 gives 75 at 5 nm where 250 gives 76: one of the two is off.)
- **Slips in the paper.** ξ = k_Au/k_w printed as 512 (317/0.6 = 528); Fig. 8's η fits Eq. 49 without its 1/3.
- **Found.** Fig. 2's numbers follow σ_ext, not σ_abs: Johnson & Christy at 520 nm give σ_ext = 34,404 nm², 0.8%
  from the 34,680 that 9.2 °C needs; σ_abs gives 5.3 and 17.8 °C. Fig. 6 is within 3% of the exact solution. Fig. 7e
  is -36% to +18% of the exact Γ, and its first row does not fit Fig. 6 (at R = 5 nm it needs a surface 0.55 T₀ hot
  when the centre peaks at 0.48 T₀).

### Hu & Hartland, J. Phys. Chem. B 106, 7029 (2002), [doi 10.1021/jp020581+](https://doi.org/10.1021/jp020581+)

`baffou2011` (HU_HARTLAND). Gold spheres in water after a pulse.

- **Their model (Eqs. 2-3, after Cooper 1977; SIM).** A sphere at a uniform ΔT₀ = 80 K cooling into water, T and the
  flux continuous at its surface (G → ∞), read at r = 2R/3; k_Au = 317, k_w = 0.611 W/(m K), ρ = 19.3 and 1.0 g/cm³,
  c_p of water 4.18 J/(g K), of gold 0.129 (printed "129").
- **Table 1, calculated (SIM).** Stretched exponentials, τ (ps) and β: 15 nm 17, 0.35; 26 nm 55, 0.40; 40 nm 129,
  0.43; 50 nm 199, 0.44. Their fitting window is not stated: here 0-1 ns (HU_WINDOW). With G → ∞ the problem has no
  length scale, so β is the same at every size, 0.456 fitted to the exact curve.
- **Table 1, measured (MEAS, context).** τ = 10 ± 5, 50 ± 10, 130 ± 20, 270 ± 30, 380 ± 40 ps, β = 0.6-0.7, for 5,
  15, 26, 40, 50 nm. Eq. 4's τ = 0.159 R² ps/nm² matches the table only with R the diameter.
- **Found.** Their calculated τ are 11-16% above the exact solution's fitted over 0-1 ns (HU_WINDOW). Fitted their way,
  over their Fig. 1's 0-0.49 ns (HU_THEIR_WINDOW) and normalised from a reference 2.3 K below the ambient (HU_BELOW),
  the exact solution gives Table 1 within 2%: most likely a 298 K room against 300 K (VALIDATION.md, "Hu & Hartland's
  fit").

### Ekici et al., J. Phys. D 41, 185501 (2008), [doi 10.1088/0022-3727/41/18/185501](https://doi.org/10.1088/0022-3727/41/18/185501)

`ekici2008`. Ekici, Harrison, Durr, Eversole, Lee & Ben-Yakar: a gold rod in water after a 250 fs pulse.

- **Inputs (SIM).** Rod 48 × 14 nm (LENGTH, DIAMETER; a cylinder in the heat model, a capped one in the optics); G =
  105 MW/(m² K) to water (CONDUCTANCE); water k 0.61, ρ 1000, c_p 4184; gold k 320 (`Gold(thermal="ekici2008")`).
  Their rod is lumped (Biot ~10⁻³) with two temperatures, C_e = 70 T_e J/(m³ K), g = 2.0×10¹⁶ W/(m³ K), C_l(T) a
  fifth-order polynomial (Table 1); the water 2D-axisymmetric by finite volumes from 0.25 nm cells, zero flux outside
  (the domain's size not stated). A_abs = 5127 nm² at 756 nm (Table 2).
- **Fig. 10 [fig] (EKICI_HEATING, EKICI_COOLING).** At 4.80 J/m² the sphere of the rod's volume (R = 12.08 nm) is
  within 5% of the rod while heating and 15% while cooling. Figs. 4-6 at 4.70 J/m²: the rod peaks at 1270 K at 30 ps;
  melting starts at 5.10 J/m² (not used).
- **Found.** Heated alike (Baffou's lattice source, τ_e = 1.7 ps), rod/sphere - 1 is within 1.7% while heating, as
  theirs, but up to 31% while cooling, twice their 15%; their model is nonlinear and read off a figure.

### Zograf et al., Nano Lett. 17, 2945 (2017), [doi 10.1021/acs.nanolett.7b00183](https://doi.org/10.1021/acs.nanolett.7b00183)

`zograf2017`. Zograf, Petrov, Zuev, Dmitriev, Milichko, Makarov & Belov, read in the reprint in Zograf's thesis.

- **Their finite-element model (Methods, SIM).** Crystalline silicon spheres 100-400 nm on glass in air under a plane
  wave of 632.8 nm at 2 mW/µm² (INTENSITY); ε_Si = 15.072 + 0.152i (SILICON; Aspnes & Studna's), ε_Au = -11.573 + 1.259i
  (GOLD), ε_glass = 2.123 (GLASS; Malitson's fused silica to 2e-4); k of air 0.022 (AIR_K), water 0.6, glass 0.8
  W/(m K); silicon's and gold's k not stated (bulk here); a 2 µm domain with q = h(T_ext - T), h = 2k/D on each
  hemisphere; a segment 20 nm thick cut off the bottom of every sphere (CUT). Eq. 1, ΔT = I C_abs/(2π k D), the
  closed form in a homogeneous medium.
- **Fig. 6b (SIM, their curve read at 600 dpi, 1 px per K; FIG6B, FIG6B_GOLD).** 150 K at the magnetic dipole (D =
  159.5 nm), 543 K at the magnetic quadrupole (229.6 nm); gold 90, 109, 120, 135, 135 K at D = 150, 200, 250, 300,
  350 nm and 136 K at 360 nm, where the axis ends. The text's "about 100 K" and "about 600 K" (p. 2949), used until
  14 December, are the measured circles (about 95 and 615 K). Their silicon ε 15.072 + 0.152i (Aspnes, ref. 39);
  silicon's and gold's k not stated; the SI (S1-S14, Figs. S1-S6) adds nothing on the substrate or the source.
- **Found.** On glass the peaks are at 159.5 and 229.7 nm, 128 and 495 K; gold reaches 143 K.

### Fiedler et al., ACS Photonics 12, 5668 (2025), [doi 10.1021/acsphotonics.5c01417](https://doi.org/10.1021/acsphotonics.5c01417), with SI

`fiedler2025`. Fiedler, Monin, Sugimoto, Fujii, Albrecht & Polman (AMOLF): a laser-heated silicon sphere on a 15 nm
Si₃N₄ membrane in vacuum.

- **Their model (SI Table S1, p. S9; pp. S7-S8; SIM).** Finite elements, steady, a quarter; all outer faces at 293 K;
  sphere R = 125 nm (RADIUS), membrane 15 nm (THICKNESS), 10 × 10 µm (SIDE; 30 × 30 µm for Fig. 5, p. 5672, checked
  at 15 × 15 µm in Fig. S14); 80% of the laser's output reaching the sample (DELIVERED), spot radius 600 nm (SPOT);
  σ_abs(442 nm) = 40,010 nm² (SIGMA; Mie in vacuum, the substrate left out of the optics), spread evenly in the
  sphere; Si k 148 W/(m K), ρ 2.33 g/cm³, c_p 0.71 J/(g K); Si₃N₄ k 32 (bulk 3.2 gave "unrealistic" results, Fig.
  S13), ρ 3.44, c_p 0.7; no interface conductance, no radiation; mesh 0.9 nm at the contact, boundary layers from
  0.5 nm. The contact a flat patch of 1-700 nm² (2,827 nm² the largest in Fig. S9).
- **Their numbers at 9.6 mW (p. 5672, SI Fig. S9; PAPER).** Rises: "a temperature increase close to 670 °C" at
  3 nm² and "a minimum temperature increase of 450°" at 2,827 nm² (SIM), so 670 and 450 K. The measured 585 ± 12 °C
  (Fig. 4) is a temperature: a 565 K rise against 293 K (MEAS), matched by about 100 nm². About 100 nm² matches
  4.8-9.6 mW and about 3 nm² 1.2-2.4 mW.
- **Their transient (p. 5672).** "350 K/ns", reaching the melting point "within 39 ns" at 10⁶ W/cm². The two disagree:
  1387 K in 39 ns is 36 K/ns, and Table S1's constants give 30-40 K/ns lumped, so "350" is likely 35.
- **Found.** 505 K at 2,827 nm² against their 450; at 3 nm² 3,029 K against their 670, and the closed-form constriction
  of two half-spaces joined by the disk, (1/k_Si + 1/k_N)/(4a), agrees with ours. Open: ask the authors.

### Setoura et al., ACS Nano 7, 7874 (2013), [doi 10.1021/nn402863s](https://doi.org/10.1021/nn402863s), with SI

`setoura2013`. Setoura, Okada, Werner & Hashimoto: a 100 nm gold sphere on glass, CaF₂ and sapphire, in air,
glycerol and water, CW at 488 nm.

- **Inputs (SI Table S1; MEDIA, SUBSTRATES, K_AU).** k (W/(m K)): air 0.024, glycerol 0.28, water 0.6, glass 1.0, CaF₂
  9.72, sapphire 42.0, Au 314. C_abs on sapphire from Mie with an effective index (SI Table S4; C_ABS): 1.75×10⁻¹⁴ m²
  in air, 1.46×10⁻¹⁴ in glycerol, 1.54×10⁻¹⁴ in water; on glass in water 1.59×10⁻¹⁴.
- **Their model (Eqs. 3-7, SI S8; SIM).** "2-D (x-z plane)": a disk of 100 nm in rectangles of 800 × 1600 nm (medium)
  and 600 × 1600 nm (substrate), outer edges at 293 K (AMBIENT), no Kapitza term: a planar cut, not a sphere, so its
  k_eff is context only. Contacts (Scheme 2): a point, sunk 0.3 nm (SUNK), or 0.3 and 1.0 nm apart.
- **Eqs. 1-2.** ΔT_p = C_abs I/(4π k a), k the mean (k_med + k_sub)/2 or an effective k_eff.
- **Table 1 (TABLE1),** k_eff in W/(m K), measured (MEAS) / simulated (SIM):

  | Medium | glass | CaF₂ | sapphire |
  | --- | --- | --- | --- |
  | air | 0.2 / 0.23 | 0.6 / 0.54 | 1.1 / 0.60 |
  | water | 0.8 / 0.80 | 2.7 / 3.25 | 3.9 / 5.43 |
  | glycerol | 0.6 / 0.55 | 2.5 / 2.44 | 3.7 / 3.85 |

- **SI Fig. S13-1 (SIM; FIG_S13).** The half-embedded sphere on sapphire at 28.2 mW/µm²: T_p = 361, 350, 353 K in air,
  glycerol, water. In air the contact model moves T_p from 333 to 806 K on sapphire at 6.3 mW/µm² (main text).
- **Found.** The half-embedded isothermal sphere is Eq. 1 with the mean k, to 6e-5 for k up to 1,750 apart; with real
  gold the mean departs by up to 5% (sapphire).

### Barella et al., ACS Nano 15, 2458 (2021), [doi 10.1021/acsnano.0c06185](https://doi.org/10.1021/acsnano.0c06185), [arXiv 2108.10954](https://arxiv.org/abs/2108.10954)

`mie_absorption` and the materials. Single gold spheres 48-103 nm on glass, sapphire and graphene-coated glass, in
water, at 532 nm.

- **Their optical FEM (SIM).** σ_abs(532 nm) of an 80 nm sphere: 16.9×10³ nm² on glass, 18.9×10³ nm² on sapphire.
- **Measured slopes (Fig. 5c, MEAS, context).** 62 ± 1 (glass), 51 ± 1 (sapphire), 77 ± 1 (graphene) K µm²/mW.
- **Found, open.** Ours is 5-7% above theirs on glass and 9-12% below on sapphire (lit from above or below): theirs
  rises 12% from glass to sapphire, ours falls 5%. ESI §2.2 (p. 8), read 14 December: CST 2019, scattered field
  against the substrate alone; the sphere 2 nm embedded or 2 nm apart (within 3%, Fig. S6); "s-polarized", no side
  or angle; gold "fitted from" Johnson & Christy (their Fig. S6 broader than J&C: 12.7 at 462 nm, 0.755 at 702 nm,
  10³ nm²); glass 1.52 (soda-lime, Marienfeld), sapphire 1.77; no water index; the normalization not stated
  (VALIDATION.md, "Barella's inputs, read").

### Rouxel et al., J. Phys. Chem. C 124, 15625 (2020), [doi 10.1021/acs.jpcc.0c04709](https://doi.org/10.1021/acs.jpcc.0c04709)

`rouxel2020`. Rouxel, Diego, Medeghini, Maioli, Rossella, Vallée, Banfi, Crut & Del Fatti: single gold
disks on sapphire after one pulse.

- **Their model (p. 15627, SIM).** Finite elements, axisymmetric, in time with 10 ps steps; a uniform ΔT₀ in the disk at
  t = 0; sapphire a half-sphere of 1 µm (SUBSTRATE); c_Au = 2.5, c_Al₂O₃ = 3.1 MJ/(m³ K), k_Au = 317, k_Al₂O₃ = 25 W/(m
  K) (`Gold(thermal="rouxel2020")`, `Sapphire(thermal="rouxel2020")`). The conditions on the outer sphere and the
  disk's free faces are not stated: T = 0 and insulated here.
- **Measured (MEAS; MEASURED_TAU, FITTED).** τ₁ about 0.7 ns (h = 18 nm) and 1.7 ns (40 nm) beyond 500 ps, fitted with
  G = 75 ± 10 and 60 ± 10 MW/(m² K). One passage quotes τ₁ ≈ 2 ns for 18 nm.
- **Fig. 4c (SIM; FIG4C).** The normalized mean of four disks at G = 70 MW/(m² K) (FIG4C_G); log axis 167.5 px a
  decade, a pixel 1.4% of the value:

  | h, D (nm) | 1.0 ns | 1.5 ns | 2.0 ns | 2.5 ns |
  | --- | --- | --- | --- | --- |
  | 18, 80 | 0.241 | | 0.0593 | 0.0300 |
  | 18, 160 | 0.255 | | 0.0729 | 0.0409 |
  | 40, 80 | | 0.385 | 0.280 | 0.203 |
  | 40, 160 | 0.550 | | 0.300 | 0.225 |

- **Fig. 4d (SIM; FIG4D).** τ₁ (ns) of "exponential fits of the FEM-simulated cooling dynamics" at D = 100 and 140 nm;
  173 px a ns at h = 18 nm, 86.5 at 40 nm (a pixel 0.006 and 0.012 ns):

  | G (MW/(m² K)) | 18 nm: D 100 | 140 | 40 nm: D 100 | 140 |
  | --- | --- | --- | --- | --- |
  | 50 | 0.971 | 0.991 | 2.139 | 2.173 |
  | 60 | 0.809 | 0.832 | 1.809 | 1.850 |
  | 80 | 0.624 | 0.642 | 1.387 | 1.434 |
  | 100 | 0.512 | 0.529 | 1.139 | 1.185 |

  Their fit is not stated. e^{-t/τ} of amplitude 1 fitted to the normalized mean over 0-2.5 ns (FIT_WINDOW,
  `fitted_tau`) reproduces them: inferred.
- **Found.** Fig. 4c within 2.5%, Fig. 4d within 1.1%.

### Panais et al., J. Phys. Chem. Lett. 14, 5343 (2023), [doi 10.1021/acs.jpclett.3c00653](https://doi.org/10.1021/acs.jpclett.3c00653)

`panais2023`. Panais, Rouxel, Lascoux, Marguet, Maioli, Banfi, Vallée, Del Fatti & Crut: gold disks on
sapphire and on membranes under an 80 MHz pulse train.

- **Their reference case (pp. 5347-5348, Fig. 3a; SIM).** A disk D = 100 nm, h = 10 nm on a silica membrane h_m = 40
  nm, D_m = 2 µm, G = 100 MW/(m² K) (CONDUCTANCE); c = 2.49 and 1.59 MJ/(m³ K), k = 317 and 1.4 W/(m K) for gold and
  silica; the membrane's faces insulated, its rim at the bath; 2D axisymmetric in frequency: h̃(f), then T(t) under
  Dirac pulses at 80 MHz (REPETITION) by the inverse Fourier transform. Convention e^{+iωt}. Fig. 3c's variants halve
  G, D_m, h_m and k_m in turn (VARIANTS). The isothermal limit h̃ = (1/GS)/(1 + 2πifτ), τ = h c_Au/G = 0.25 ns.
- **Fits to the measurements (Fig. 4; MEAS).** SiO₂ G = 120 MW/(m² K) with bulk k; Si₃N₄ G = 150, k = 1 W/(m K);
  sapphire G = 65 ± 10, k = 25. Leaving out the train shifts G and k by about 15%.
- **Fig. 3 (SIM)**, axes from their tick marks at 400 dpi: f 87 px a decade; |h̃| 111.4 px a decade, phase 314 px a
  rad; Fig. 3d 505 px a unit; Fig. 3f 466 px a decade, 278 px a ns. A pixel is 2% of |h̃|, 0.003 rad, 0.002 in Fig.
  3d, 0.5% in Fig. 3f. From 1 MHz on the reference's black line lies under the four dashed ones: its visible edge is
  read (about 2 px low, 4%); at 300 MHz it is hidden.
  - |h̃|/|h̃(1 kHz)| (FIG3C_MODULUS): 0.788 at 1 MHz, 0.500 at 10 MHz, 0.369 at 30 MHz, 0.2353 at 100 MHz, 0.0647 at
    1 GHz.
  - Phase (rad; FIG3C_PHASE): -0.0446 at 100 kHz, -0.2691 at 1 MHz, -0.5414 at 30 MHz, -0.7006 at 100 MHz, -0.9347 at
    300 MHz, -1.2651 at 1 GHz.
  - Fig. 3d, the change of |h̃| when halved, at low f (FIG3D_LOW): G 0.116, D_m 0.173, h_m 0.759, k_m 0.878; at 80 MHz
    (FIG3D_80MHZ, the mean of 6 px either side of its dashed line): G 0.295, k_m 0.228.
  - Fig. 3f, ΔT' = (T - T(0⁻))/(T(0⁺) - T(0⁻)) under the train (FIG3F), at 0.5, 1.0, 1.5, 2.0, 2.4 ns: reference
    0.4029, 0.2288, 0.1639, 0.1252, 0.1056; G/2 0.5057, 0.3233, 0.226, 0.1655 (to 2.0 ns); k_m/2 0.4825, 0.3233,
    0.2374, 0.185, 0.1587; h_m/2 0.2966 at 1.0 ns, 0.1735 at 2.4 ns.
  - Fig. 3e, the level before each pulse T(0⁻)/T(0⁺) at 12 ns (FIG3E_BEFORE): reference 0.219, D_m/2 0.255, h_m/2
    0.343, k_m/2 0.362.
- **Found.** |h̃| within 4.8%, the halvings within 1.1%, the cooling under the train within 2.9%. Explained: their
  level before each pulse, 0.219 against our 0.090, is ours with the zero-frequency term counted twice, 0.216
  (`doubled_dc`; VALIDATION.md, "The DC term counted twice").

### Panais et al., Nanoscale 16, 12071 (2024), [doi 10.1039/d4nr01060d](https://doi.org/10.1039/d4nr01060d)

`panais2024`. The same authors: gold disks on 15 and 50 nm Si₃N₄ membranes.

- **Their model (§2.2, Methods §4.4; SIM).** As Panais 2023 with Si₃N₄ h_m = 15 or 50 nm (THICKNESSES), D_m = 2 µm;
  c = 2.49 and 2.13 MJ/(m³ K), k_Au = 317, the fitted k_m = 1 W/(m K) and G = 150 MW/(m² K) (CONDUCTANCE) for both
  thicknesses, "uncertainties of the order of 10%" (`SiliconNitride(thermal="panais2023")`). Samples D = 97 ± 12 nm
  (TEM), modelled as 100 × 10 nm.
- **Eq. 1.** A point source on a slab with insulated faces, by images at z = 2n h_m; the crossover κ_m t ≈ h_m² is
  about 0.5 ns for 15 nm and 5 ns for 50 nm.
- **Fig. 3c, printed on the maps (SIM; FIG3C).** Q_max, the disk's ΔT/ΔT₀ after one pulse: 15 nm 0.72 at 0.1 ns, 0.1
  at 10 ns; 50 nm 0.72, 0.23, 0.03 at 0.1, 1, 10 ns; printed to two decimals (FIG3C_ROUNDING). At 15 nm and 1 ns their
  0.34 (FIG3C_15NM_1NS) is not what their own Fig. 3a's dashed curve gives there, 0.316: a note.
- **Fig. 3a, b (SIM)**, at 400 dpi: 242.7 px a ns; Fig. 3a 552 px a unit (a pixel 0.002), Fig. 3b 461 px a decade (a
  pixel 0.5%); each curve by its colour, the dashed ones only where both of a colour show.
  - Fig. 3a, 15 nm, one pulse (FIG3A_SINGLE), at 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 2.9 ns: 0.5403, 0.4099, 0.3161,
    0.2745, 0.2491, 0.2237, 0.2083. Under the train (FIG3A_TRAIN): 0.4991 at -0.06 ns (the level before the pulse),
    0.7074, 0.6594, 0.6187, 0.5942 at 0.5, 1, 2, 2.9 ns.
  - Fig. 3b, ΔT' under the train (FIG3B_PRIMED): 15 nm 0.2784, 0.2421, 0.2137, 0.1943 at 1.5, 2.0, 2.5, 2.9 ns; 50 nm
    0.2338, 0.1627, 0.1221, 0.0983, 0.0827 at 1.0, 1.5, 2.0, 2.5, 2.9 ns. Dashed (FIG3B_DASHED): 15 nm 0.2603, 0.1855,
    0.1411 and 50 nm 0.2068, 0.1033, 0.0642 at 1.0, 2.0, 2.9 ns.
- **Measured (context).** ΔT three times higher on 15 nm at 2.7 ns; their model's level before the next pulse about
  50% above the measured one, put down to the air.
- **Found.** One pulse within 1.9% of Fig. 3a, Q_max within Fig. 3c's rounding, ΔT' under the train 4% below Fig. 3b
  (not explained). Explained: their level before each pulse, 0.50 against our 0.295, is ours with the zero-frequency
  term counted twice, 0.491 (as in Panais 2023).

### Park et al., J. Phys. Chem. C 116, 26335 (2012), [doi 10.1021/jp308130d](https://doi.org/10.1021/jp308130d)

`park2012` (context). Park, Huang, Wang, Murphy & Cahill: gold rods on crystalline quartz.

- **Samples (MEAS).** CTAB-coated rods L = 44 ± 4 nm, d = 11 ± 1 nm (RADIUS, LENGTH), 5% coverage; C_Au = 2.48 MJ/(m³ K)
  (C_AU); pump and probe at the longitudinal plasmon.
- **Their model (§IV, Fig. 6, Eq. 3).** Not a rod on quartz: a cylinder 11 × 44 nm whose axis holds a sink of 0.1 nm
  radius and infinite heat capacity, behind a layer standing for G_s on a contact strip w = 5.5 nm wide (CONTACT); the
  quartz does not appear, and the interface layer's heat capacity is printed two ways. It cannot be rebuilt.
- **Fitted over 30-1500 ps (WINDOW; MEAS).** In air G_s = 140 ± 14 MW/(m² K) (G_S) to the quartz and G_f = 4 ± 4 to the
  air, a single exponential (115 at 100 °C, 107 in vacuum); in liquids G_f = 36 ± 4 (methanol), 32 ± 6 (ethanol),
  30 ± 5 (toluene), 25 ± 4 (hexane).
- **Fig. 8a's fitted line (red; FIG8A),** at 400 dpi, 152 px a decade, 0.3645 px a ps: ΔT_r = 8.59×10⁻⁴, 2.91×10⁻⁴,
  1.016×10⁻⁴, 3.68×10⁻⁵ at 186.6, 598.0, 1009.6, 1421.0 ps; its slope τ = 0.391 ns (FIG8A_TAU; 0.381 before 600 ps,
  0.402 after).
- **Found.** A 3D rod on a quartz half-space (k = 8.7) with their G_s on a 5.5 nm strip gives τ = 0.330 ns; G_s = 116
  MW/(m² K) gives theirs.

### Duh et al., Nat. Commun. 11, 4101 (2020), [doi 10.1038/s41467-020-17846-6](https://doi.org/10.1038/s41467-020-17846-6)

`duh2020`. Silicon nanoblocks on quartz: their absorption follows their temperature.

- **Index of hot silicon at 561 nm (Methods, Eqs. 1-2; INDEX_FIT).** n = 2.88×10⁻⁴ (T - 300) + 3.98, k = 1.04×10⁻²
  e^{T/353 K}, fitted to ellipsometry of a 150 nm film from 300 to 700 K, used by them to 1000 K (Supp. Fig. 9c;
  σ_abs at 300 and 700 K in Supp. Fig. 10, plotted, not read off).
- **Table 1 (p. 8).** Si ρ 2329, c_p 712 (SILICON); quartz 2648, 739; oil 1050, 1760 (OIL), ρ and c_p constant at
  300 K; air ρ 1.161, c_p 1000; k "as a function of T" from the literature (refs. 42-46), printed as ranges: Si
  260-20, quartz 1.29-11.52, air 0.026-0.094, oil 0.14-0.016 W/(m K). The ranges are the ends of
  curves in T: silicon's is ours from 200 K to the melting point (266 at 200 K, 22.7 at 1500 K); air's is Lemmon &
  Jacobsen, [Int. J. Thermophys. 25, 21 (2004)](https://doi.org/10.1023/B:IJOT.0000022327.04529.f3) (ref. 42;
  `materials.air_thermal`) from 295 to 1548 K; quartz's 1.29 is the clear fused quartz of Powell, Ho & Liley, NSRDS-NBS
  8 (1966), Table 14 (ref. 43; `materials.fused_silica_thermal`) at 255 K, and 11.52 lies near 1700 K on it extrapolated
  (the table ends at 6.20 at 1400 K). Crystalline quartz (√(k∥ k⊥) = 8.7 at 293 K) falls as it heats; along c NSRDS-8
  gives 11.6 at 273 K, near the 11.52. Their Fig. 3 heats as fused quartz along its curve would, their Fig. 4b cools as
  a quartz of 8.7 or more would (VALIDATION.md, "Fig. 4b on fused quartz"). `duh2020` uses Table 1 so read since 14
  December (`duh2020.table1_quartz`, the air along Lemmon), the oil held at 0.14, crystalline quartz as a variant
  (QUARTZ_VARIANTS). Ref. 44, Lange's Handbook, 17th edn.,
  Table 1.56: "glass, quartz" 1.389 at 0 °C and 1.912 at 100 °C, crystalline 13.6 and 9.0 along the axis, 7.24 and
  5.58 across it (given in mJ/(cm s K), so W/(m K) is a tenth); not what Table 1's ends read. Refs. 45 (Zeller &
  Pohl, glasses below room temperature) and 46 (CRC Handbook) not used.
- **Steady under CW light (Fig. 3; Methods pp. 7-8; SIM).** Blocks 150 nm high, w = 60-220 nm, on quartz (index 1.46
  in their FDTD; SUBSTRATE_INDEX) in air at 561 nm; Q = I C_abs/V uniform in the block, one temperature for the block,
  C_abs(T) iterated until |(T₂₀ - T₁₉)/T₂₀| ≪ 1%; the outer boundary at 300 K; the domain's size not given.
- **Fig. 3e, f, g [colour] (FIG3),** ΔT (K) of the block against I (mW/µm²), by the colour of the dots on the colour
  bar (labels 0-800 K at 72.5 px per 200 K; the median over columns ±0.06 mW/µm² wide; colours matched to 25 RGB
  levels). Where the dots of 170 nm bunch up, 5.5-7 mW/µm², their colours are blurred: left out. The bar is pure
  red from 166 to 310 K, so a reading in that band (217, 270, 231 below) is anywhere in it. The bar starts at the
  bath (the dots at 0.25 mW/µm² read 7-29 K), unlike Fig. 4b's; for 190 nm the dots' heights, S/I = σ_sca(T) read
  through our σ_sca(T), give their colours' ΔT within 8 K at 5-7.25 mW/µm² (VALIDATION.md, "Fig. 3's colour
  scale").

  | w (nm) | 2 | 4 | 5 | 6 | 7 mW/µm² |
  | --- | --- | --- | --- | --- | --- |
  | 100 | 71 | 159 | 217 | 270 | 333 |
  | 170 | 52 | 118 | 165 | | 653 (at 7.3) |
  | 190 | 85 | 231 | 363 | 628 | 716 |

- **Cooling (Fig. 4b, p. 6; Methods p. 8; SIM).** A block 290 × 290 × 150 nm (SIDE, HEIGHT) on quartz in
  index-matching oil starts at 1500 K, 300 K around it, with no source; "the relaxation is dominated by quartz". The
  axis is in ns by the correction (Nat. Commun. 11, 5136). The curve is ΔS/S, coloured by the block's mean ΔT: the
  dots, 0.1 ns apart, read off by colour [colour] (FIG4B; the bar's labels fitted to 8 K, the colours matched to 5 RGB
  levels or better; the dark end coarse, so the last ns is uncertain to some tens of K):

  | t (ns) | 0.1 | 0.2 | 0.3 | 0.5 | 0.75 | 1 | 1.5 | 2.5 | 3 | 4 | 5 | 6 | 7 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | ΔT (K) | 771 | 677 | 613 | 529 | 437 | 379 | 298 | 195 | 150 | 95 | 59 | 31 | 6 |

  The same dots' height, ΔS/S on the right axis, labelled "Simulated NDR (%)" only in the arXiv version
  (2001.08421v1, p. 10; FIG4B_DSS, 600 dpi, the axis fitted to its major ticks within 0.07%):

  | t (ns) | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.75 | 1 | 1.5 | 2 | 2.5 | 3 | 4 | 5 | 6 | 7 | 7.5 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | ΔS/S (%) | -17.65 | -14.83 | -12.97 | -11.61 | -10.50 | -8.57 | -7.28 | -5.57 | -4.48 | -3.75 | -3.15 | -2.41 | -1.85 | -1.54 | -1.27 | -1.24 |

  The dots at 7-7.5 ns are the colour bar's "0" while ΔS/S is still -1.24%: the colours span the data's range, from
  the last dot's ΔT, not ΔT from 0. The caption: "Both show a relaxation lifetime of ~1 ns". The correction (Nat.
  Commun. 11, 5136) changed the axis's unit only, "Time (s)" to "Time (ns)". Methods: the outer boundary at 300 K,
  its distance not given; Table 1's constants from refs. 42-46 (Lemmon & Jacobsen 2004 for air, Powell, Ho & Liley
  1966, Lange's Handbook, Zeller & Pohl 1971, the CRC Handbook). The supplement has nothing on the heat.

- **Found.** Fig. 4b's colours, read as labelled, cool 1.3-5 times faster than ours for any quartz k in Table 1's range,
  at full level as at smoke; read as their data's range they are our curve: on crystalline quartz their colour's ΔT =
  0.891 (ours - 125 K) within 29 K, and their ΔS/S over our ΔT settles to a constant as the block cools (on Table 1's
  fused quartz 1.148 (ours - 382 K) within 50 K) (VALIDATION.md, "Fig. 4b's colour scale"). Fig. 3, explained: Table
  1's air and quartz are curves in T, and along them ours follows it within 9% (11.5% at 170 nm, full); held at 300 K
  ours was up to 2.4 times theirs (VALIDATION.md, "Fig. 3 with air and quartz along their curves"). On crystalline
  quartz the blocks rise five to thirteen times less, so Fig. 3 rules it out, while Fig. 4b's caption ("~1 ns") points
  to it: which quartz Fig. 4b cooled on is open (VALIDATION.md, "Fig. 4b on fused quartz"). Their domain is not given;
  their colours in Fig. 3 are their ΔT for 190 nm (their scattering gives the same within 8 K), not for 100 nm
  (VALIDATION.md, "Fig. 3's colour scale"). No block is bistable, in theirs or ours.

### Tseng et al., arXiv 2307.01490 (2023): not used

A bistable window for the Si block (`duh2020`). An a-Si cuboid 155 nm wide, 142 nm high (about 150 × 150 nm in the
model) at 785 nm: their FEM gives a bistable window of 1.98-3.05 mW/µm² with jumps of 500-600 K (Fig. 2d, e, p. 7);
measured, the upward jump at about 3 mW/µm², superlinear with exponent about 10 (Fig. 2f). The substrate, n(T), k(T)
and the thermal setup are in its Supplementary Materials, which the arXiv file does not include: to read before it
becomes a case.

### Not recorded in Part 6

- **Inputs in supplements not at hand.** Tseng 2023's (above); Russo et al.,
  arXiv 2605.00587 (2026): four of its five interface conductances, σ_abs and the intensity (for `setoura2013`).
- **Plotted and not read off.** Kanellopulos Fig. 2d; Piller 2020's drums (τ ≈ 0.02 s with Al, 0.1 s bare at 4 mm);
  Duh's Supp. Fig. 10 (σ_abs at 300 and 700 K); Panais 2024's maps (Fig. 3c beyond Q_max); Ekici Figs. 4-7.
- **Context only, not taken into a benchmark.** Wilson et al. 2002, Plech et al. 2004 and Juvé et al. 2009
  (measured G), Snell et al. 2022, Maire et al. 2022, Meenehan et al. 2015, Frazer et al. 2019.

## Part 7. Dissipative coupling: the complex g0

Read on 11 and 12 December 2026 for the complex coupling (`g0(..., dissipative=True)`), from the data sets and
models of Primo et al. 2020 on Zenodo. Their PRL and Wu et al. 2014 are not in the Zotero library; Primo's thesis is (A.
G. Primo, *Dissipation in optomechanical systems*, 2024), and its §3.5–3.6 shows the same two figures (Figs. 3.3 and
3.4, adapted from the PRL). The values below are compiled into
`validation/qnm_g0/reference/primo2020_fig2.csv` and `primo2020_fig3.csv` (the script that compiled them is not
included), whose headers say how; the
comparisons are in VALIDATION.md, "Primo 2020 split beam" (Fig. 3) and "Primo 2020 ring beside an absorber" (Fig. 2).
The materials of their two models, and the models as phofo_sim builds them, are in `benchmarks/primo2020.py`.

### Sign conventions for the complex coupling

| | time | complex frequency | dispersive | dissipative |
| --- | --- | --- | --- | --- |
| phofo_sim (`g0`) | e^{−iωt} | ω̃ = ω − iκ/2 | g_ω = Re g̃ = (dω/dx) x_zpf | g_κ = −2 Im g̃ = (dκ/dx) x_zpf |
| Primo 2020, Fig. 2 (`fig_2_*_mod.txt`) | e^{iωt} | ω̃ = ω + iκ/2 | g_ω = −Re g0 = −(dω/dx) x_zpf | g_κ = 2 Im g0 = (dκ/dx) x_zpf |
| Primo 2020, Fig. 3 (`data_fig3.csv`) | e^{iωt} | ω̃ = ω + iκ/2 | G_ω = Re(g/x_zpf) = dω/dx | G_κ = −2 Im(g/x_zpf) = −dκ/dx |

with g̃ = (dω̃/dx) x_zpf and g0 the same in Primo's convention. In both, x is along the mechanical eigenvector, whose
sign is the eigensolver's: only ratios such as g_κ/g_ω, or a motion of fixed direction, compare signs. For the same x,
phofo_sim's g_ω is minus Fig. 2's and its g_κ equal to Fig. 2's; against Fig. 3, phofo_sim's g_κ/g_ω is minus theirs
(+0.44 where they plot −0.39 at 50 nm: their frequency and their κ both rise with the offset).

### Primo et al., PRL 125, 233601 (2020), [doi 10.1103/PhysRevLett.125.233601](https://doi.org/10.1103/PhysRevLett.125.233601); data [Zenodo 3981647](https://doi.org/10.5281/zenodo.3981647)

Quasinormal-mode perturbation theory for the moving-boundary (MB) and photoelastic (PE) couplings, unconjugated
overlaps over a QNM norm, against a moving-mesh finite difference (MM) and the normal-mode (NM, |E|²) theory. Each
figure has a `.zip` with the model and the exported data (CC-BY 4.0; Fig. 2's from record 4066676).

**Fig. 2, a GaAs ring beside an absorbing ring (SIM, the model file, `fig_2_MB_mod.txt` and
`fig_2_PE_mod.txt`).**
- Model: 2D axisymmetric, azimuthal order m = 35. In (r, z): the ring over r from R − w to R, R = 3.5 µm,
  w = 0.5 µm, t = 250 nm, ε = 3.46²; outside it across the gap a doped GaAs ring 2 µm wide and as thick,
  σ = 5×10⁴ S/m, ε = 3.46² − iσ/(ε₀ω) in their sign; air from a wall at r = 70 nm (`rDead`) out to the
  absorber's outer face, 1 µm high. No PML: PEC on every outer face, the absorber touching it. A 10 nm fillet in
  their sketch is on the absorber.
- GaAs: isotropic, E = 84.62 GPa, ν = 0.312, ρ = 5317.6 kg/m³; cubic p = (−0.165, −0.140, −0.072) given in
  (r, φ, z), so the tensor turns with the azimuth (`Material.photoelastic_frame = "cylindrical"`); the doped ring
  has no photoelastic term. Their norm is the dispersive one, ∫ (ε + (ω/2) ∂ε/∂ω) E·E.
- The mode pair: the optical mode near 200 THz (Q 97 at 20 nm, 6357 at 150 nm), the breathing mode at 4.0944 GHz
  (m_eff 5.894 pg, x_zpf 0.5897 fm). Values in kHz (g/2π), Fig. 2's sign:

| gap (nm) | f_opt (THz) | Q | g_ω,MB MM | g_κ,MB MM | g_ω,MB QNM | g_ω,PE MM | g_κ,PE MM | g_ω,MB NM | g_κ,MB NM |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 20 | 199.994 | 96.59 | 90.78 | 75.07 | 92.88 | 242.44 | −13.321 | 102.11 | −2.11 |
| 49.2 | 201.792 | 465.1 | 47.22 | 7.163 | 48.62 | 248.77 | −2.719 | 48.95 | −0.21 |
| 83.7 | 202.374 | 1402.6 | 39.32 | 1.451 | 40.49 | 250.98 | −0.8956 | 40.50 | −0.058 |
| 115.5 | 202.578 | 3053.7 | 37.35 | 0.5172 | 38.46 | 251.77 | −0.4157 | 38.45 | −0.025 |
| 150 | 202.677 | 6357.5 | 36.55 | 0.2126 | 37.62 | 252.16 | −0.2038 | 37.62 | −0.012 |

- Their own QNM g_ω,MB is 2.3 to 3.0% above their moving mesh, g_κ,MB 0.8 to 4.6% [derived]; the PE QNM values are
  within 0.01%. The NM theory misses g_κ: of the wrong sign and 18 to 38× too small for MB, 2.5 to 2.7× too
  small for PE.

**Fig. 3, a split-beam nanocavity (SIM, the model file, the mesh saved with it, and
`data_fig3.csv`; the device of Wu et al. 2014, below).**
- Model: one silicon nanobeam, 540 × 220 nm, ε = 11.7 (relative permittivity, not the index 3.48 the material also
  lists), cut across at x = 0 by a 72 nm slot (2 r_x,min). Each half has 13 elliptical holes, n = 0 to 12, centred at
  x_n = a_0 + … + a_n with a_n = a − (a − a_min) 2^(−n²/16), a = 355 nm × s, a_min = 352 nm × s,
  s = 214.47/194 × 199.75/194 ("to match experimental result"); semi-axes tapered the same way, 36 → 115 nm along x
  and 132.5 → 187.5 nm across. Each half ends at L_beam = x_12 + a = 5.641 µm. A Move by −a_min in their 2D part
  would put hole 0 on the slot; it is switched off, and the saved mesh has the 13 holes (hole 0 at 400.8 nm, half
  width 36 nm; checked to 0.2 nm against `geom.split_beam`, 12 December 2026). The halves move ±gap_z/2 along z.
- Mechanics: the half at +x alone, a cantilever clamped at x = L_beam; isotropic Si, E = 170 GPa, ν = 0.28,
  ρ = 2329 kg/m³; p11 = −0.101, p12 = 0.0094, p44 = −0.051. **Both physics are first order**
  (`order_displacement` 1, `order_electricfield` 1). The cantilever's 7.164 MHz is that of linear tetrahedra: their
  own mesh solved with linear elements gives 7.164 MHz [derived]; converged it is about 6.90 MHz (phofo_sim, order
  3). Optics: air 2.5 µm, PML 0.5 µm, PEC on y = 0.
- Values (`data_fig3.csv`, rows with f_m < 7.4 MHz as their notebook selects them), G in GHz/nm, Fig. 3's sign:

| offset (nm) | f_opt (THz) | Q | G_ω QNM | G_κ QNM | G_ω NM | G_κ NM |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | 195.902 | 20458 | 0.1293 | 0.0079 | 0.1291 | −6×10⁻⁶ |
| 25 | 195.916 | 13719 | 1.0077 | −0.3579 | 1.0080 | −7×10⁻⁵ |
| 50 | 195.945 | 6899.7 | 1.8735 | −0.7273 | 1.8717 | −2.7×10⁻⁴ |
| 75 | 195.996 | 3757.3 | 2.6072 | −1.1026 | 2.5991 | −6.9×10⁻⁴ |
| 100 | 196.062 | 2290.7 | 3.1367 | −1.4817 | 3.1174 | −1.4×10⁻³ |

- [derived] The slopes of their own f_opt and f_opt/Q over the offset at 50 nm (fits of degree 2 and 3 over 0–100,
  20–80 and 30–70 nm; f_opt is given to 1 GHz): dω/2π 1.61 to 1.70 GHz/nm, dκ/2π 0.754 to 0.759 GHz/nm. Their QNM
  G_ω is 10 to 16% above that slope (integrated over 0 to 100 nm it gives 179 GHz where f_opt rose 160 GHz); their
  |G_κ| is 4% below. The PE part of their G_κ is 10⁻⁶ of the MB part at every offset.
- Thesis, p. 83: at a z-gap of 25 nm the simulated Q is about 14k against a measured 12k, the z-gap of the device
  uncertain by about 25 nm.

### Wu et al., PRX 4, 021052 (2014), [doi 10.1103/PhysRevX.4.021052](https://doi.org/10.1103/PhysRevX.4.021052)

The measured split-beam device of Primo's Fig. 3 (a torque sensor), the largest intrinsic dissipative coupling in an
integrated device at the time (Primo thesis, p. 83). Context, not a benchmark: its geometry is Primo's model of it.
Its measured dispersive and dissipative couplings are shown only as bands in Primo's Fig. 3 (thesis Fig. 3.4),
which the QNM theory meets and the NM theory misses for G_κ. Quoted at second hand: g_OM ≈ 2 GHz/nm and
dγ_i/dx ≈ 300–500 MHz/nm measured, and −1.5 GHz/nm and 130 MHz/nm simulated (Tz, 60 nm gap): not checked against
the paper, which is not in the library.

### Wu, Gurioli and Lalanne, ACS Photonics 8, 1522 (2021), [doi 10.1021/acsphotonics.1c00336](https://doi.org/10.1021/acsphotonics.1c00336)

Read on 15 December 2026 from the Zotero library (a perspective, no data set), for `optics.ModeVolume`. Eq 3, the
complex mode volume at r for a dipole along the unit vector u:
Ṽ(r, u) = ∫ (ε E·E − μ H·H) d³r / (2 ε(r) [E(r)·u]²), unconjugated, the integral regularized (by a PML). Time
e^{−iωt}, ω̃ = ω − iκ/2: phofo_sim's convention. ε here is absolute, but ε₀ cancels: with the curl-curl
eigenproblem −∫ μ H·H = ε₀ ∫ ε_r E·E, so Ṽ = ∫ ε_r E·E / (ε_r(r) [E(r)·u]²) (with ½ ∫ ω ∂ε/∂ω E·E added in a
dispersive material). Eq 4, a small perturber of polarizability α (along u) at r: Δω̃ = −ω̃ α / (2 Ṽ(r, u)), α in
volume units; the units follow from first-order QNM perturbation theory, dω̃/ω̃ = −∫ Δε E·E / (2 · ∫ ε E·E), with
∫ Δε E·E → ε_b α (E·u)² for a sphere in a medium ε_b: α = 4π a³ (ε − ε_b) / (ε + 2ε_b), the dipole moment
p = ε₀ ε_b α E. The paper's line below eq 4, Δκ = ωα [Im(1/Ṽ) − Re(1/Ṽ) / (2Q)] for a real α, follows from eq 4 and
is a test in tests/test_mode_volume.py. Fig. 3a (eq 4 against full-wave solves for plasmonic perturbers) is shown, not
tabulated: phofo_sim's own check of eq 4 is `mie_sphere.run_perturber`, with beads beside and in a silicon sphere
(VALIDATION.md, "Complex mode volume and the shift of a small particle").

The experiment of their Fig. 3b: Cognée et al., Optica 6, 269 (2019),
[doi 10.1364/OPTICA.6.000269](https://doi.org/10.1364/OPTICA.6.000269) ([arXiv 1811.11726](https://arxiv.org/abs/1811.11726)),
read on 15 December 2026 from the Zotero library (the supplement is not in it). Their eq 2 is eq 4 above,
Δω̃/ω̃ = −α ε(r₀) Ẽ²(r₀) / ∫ (ε Ẽ² − μ₀ H̃²) d³r = −α / (2Ṽ), with the same norm (QNMEig normalizes it to 1, so
Ṽ = [2 ε(r₀) Ẽ²(r₀)]⁻¹) and α as phofo_sim takes it: the static α = 4π R³ (ε − ε_b) / (ε + 2ε_b) of a sphere in the
medium at r₀. A GaAs photonic-crystal cavity (four missing holes in a hexagonal lattice, a = 331 nm, holes of
206 nm, a membrane of 320 nm, index 3.46 in the model) scanned by a near-field fiber tip: the measured Q (2300 ± 40
alone; QNMEig's is twice that) rises at some tip positions and falls at others, which eq 1 (|E|² over the energy)
cannot give and eq 2 does. Their check of eq 2 is the one of `mie_sphere.run_perturber`: a full solve with the
perturber on the same mesh as without it. Eq 2 drops the perturber's coupling to every other mode (a background
Green tensor); with it, they bound α for an accurate Δκ by |Im(Ṽ⁻¹) / Re(Ṽ⁻¹)| times a factor of the near field, so
Δκ is predicted at best as accurately as Δω, and less well as Q rises. Their maps of Re(Ṽ⁻¹) and Im(Ṽ⁻¹) 30 nm above
the membrane, measured and computed, differ by about 10 times between the two parts. Context, not a benchmark: no
tabulated values, and the tip's polarizability was rescaled by 1/4 to match.

## Part 8. Piezoelectric devices (15 December 2026)

Published piezo-optomechanical and piezoacoustic devices, for the device benchmarks in `phofo_sim/benchmarks` (module
named in each section). Read on 15 December 2026 in the PDFs of the group's Zotero library with their supplements
(Stockill 2022 in its arXiv version); figures read off at 300-1200 dpi, calibrated on axis ticks or scale bars. Page
conventions are given per section.

Tags: **[read p.N / Fig. X / Table Y]** printed in the paper; **[read off Fig. X: precision]** measured on the figure;
**[derived: how]** our arithmetic; **[guess]** not stated, assumed. Only the papers' numbers are here; what phofo_sim
gives against them is in VALIDATION.md.

| Paper | Module | Material, cut | The paper's simulated targets | Geometry |
| --- | --- | --- | --- | --- |
| Arrangoiz-Arriola 2018 | `arrangoiz_arriola2018` | LiNbO3 X-cut, Z along the beam | cell bands, defect modes, g | cells complete but the block width; gates read off |
| Jiang 2019 | `jiang2019` | LiNbO3 X- and Y-cut, turned φ | cell bands (optical, mechanical, shield), g0(φ) | cells and taper complete (taper read off); walls' face not stated |
| Jiang 2020 | `jiang2020` | LiNbO3 X-cut 135° | mirror-cell bands at X-cut 135°, leakage, IDT efficiency | OMC as Jiang 2019; IDT only by its pitch |
| Dahmani 2020 | `jiang2020` (`run_idt_cell`) | LiNbO3 X-cut, SH along Y | IDT cell f_s, f_p, k², C0 | wall angle |
| Shao 2019 | `shao2019` | LiNbO3 X-cut, Z across the waveguide | Table S1: Δn (MB, PE, EO), VπL, g0 | 2D cross-section complete; positions read off |
| Sarabalis 2020 | `sarabalis2020` | X-cut LiNbO3 on sapphire, turned θx | k²_eff(θx), g(θx) | finger width not stated |
| Weaver 2024 | `weaver2024` | X-cut LiNbO3 on Si, 30° from Z | g_om 530 kHz, g_em ≤ 18 MHz | Table S1; cell counts read off |
| Chiappina 2023 | `chiappina2023` | -z-cut LiNbO3 on Si, Nb | cells, shield, piezo box g_pe, OMC, whole device | captions complete; taper read off |
| Mirhosseini 2020 | `mirhosseini2020` | AlN on Si | cells, OMC, piezo cavity, whole device | OMC holes only; piezo cavity not given |
| Stockill 2022 | `stockill2022` | (001) GaP | C_res, k²_eff of the block | read off the SEM |
| Bochmann 2013 | `bochmann2013` | AlN | none (only "in agreement") | beam only; electrodes inferred |
| Han 2016 | `hbar` (`run_han`) | AlN on Si (HBAR) | analytic g, 1.9 and 50 MHz | stack complete but the oxide |
| Chu 2017 | `hbar` (`run_chu`) | AlN on sapphire (HBAR) | semi-analytic g, 300 kHz | stack and disk complete |

### Arrangoiz-Arriola et al., PRX 8, 031007 (2018), [doi 10.1103/PhysRevX.8.031007](https://doi.org/10.1103/PhysRevX.8.031007)

For `benchmarks.arrangoiz_arriola2018`. Zotero 35U7VBF7 (PDF XSEF8HYY, 10 pages); p.N are PDF pages, p.1 = 031007-1,
appendices A-E on pp. 6-9.

- **Device.** A suspended quasi-1D phononic crystal of thin-film X-cut LiNbO3, rectangular blocks joined by short
  struts, with one longer and narrower defect cell in the centre. Two Al gates within about 200 nm of the defect, one
  on each side. Six such cavities (different defect lengths) in parallel on the two terminals of a 17-SQUID array;
  the gates' capacitance and the array form an LC resonator tunable over 5-8.3 GHz [read p.2-3].
- **What they simulated** (their ref. 28):
  - the mirror cell's bands, all polarizations, 5.5-8 GHz (Fig. 1(a)) [read p.2];
  - the defect cavity, eigenmodes and piezoelectric potential: a_def = 1.6 µm, w_def = 500 nm, a mode at 6.48 GHz
    (Fig. 1(b)) [read p.2];
  - the cavity with its clamping to the Si substrate, PMLs at the clamps and the two gates, over a_def = 1400, 1425,
    ..., 1650 nm: modes in 6-6.6 GHz with their "normalized defect-site energy" (Fig. 7(a)) and g of three modes
    (Fig. 7(b)) [read p.8, App. D];
  - g from the admittance at "the electrical terminals of a single phononic cavity" of "the full LiNbO3 structure",
    by Foster synthesis: g/2π = 1.5-2.5 MHz over the six fabricated geometries [read p.5, p.8];
  - C_r = 33 fF of the circuit "from finite-element electrostatics simulations"; the flux line adds about 10 fF
    [read p.2-3].
- **Materials.**
  - LiNbO3: 224 nm in the model ("matching those of the fabricated structures"); fabricated "approximately 200 nm",
    thinned from a 500 nm film [read p.2, Fig. 1 caption].
  - Orientation: X-cut, crystal X out of plane, crystal Z along the beam, crystal Y across it [read off Fig. 1(b)
    inset: the axis triad].
  - Sidewalls 5° (from the vertical, "sidewall angle (5°)") [read Fig. 1 caption].
  - Si substrate 500 µm, > 3 kΩ cm, a XeF2-undercut trench under the cavity [read p.2].
  - Al gates: thickness not stated; "200-nm-thick Al wires" join the cavities to the array; the gates are partly
    suspended over the trench; normal-incidence evaporation [read p.3, Fig. 2 caption]. Junctions Al/AlOx/Al [read
    p.2].
  - LiNbO3 elastic, piezoelectric and dielectric constants and density: not given (the software's library
    presumably: only the software is cited).
  - Loss: none in the model but the PMLs. Measured Q ~ 1e4 put down to clamping or material loss [read p.7, App. C].
- **Geometry.** a_def is the whole defect cell between its neighbours' boundaries (strut centres), not the block;
  w_def the defect block's width along Y.

  | Quantity | Value | Source |
  | --- | --- | --- |
  | lattice constant a | 1 µm | [read Fig. 1 caption] |
  | strut length, width | 320 nm, 240 nm | [read Fig. 1 caption]; the outer outline is 0.26-0.27 µm wide [read off Fig. 1(b) inset], so 240 nm is probably the top face or the design |
  | mirror block length | 680 nm | [derived: a − strut]; 0.70 ± 0.02 µm [read off Fig. 1(b) inset, 332 px/µm on the cell boundaries] |
  | mirror block width (Y) | not stated: 0.69 µm top face, 0.73 µm bottom face | [read off Fig. 1(b) inset: ±0.02 µm; the outlines differ by 17 nm a side, a 5° wall over 224 nm by 19.6 nm] |
  | fillets | about 70 nm convex (block corners), 60 nm concave (strut roots) | [read off Fig. 1(b) inset: ±30 nm] |
  | a_def | 1.6 µm in Fig. 1(b) | [read p.2]; 1.608 a [read off Fig. 1(b)] |
  | w_def | 500 nm | [read p.2]; 0.53 µm outer outline [read off Fig. 1(b)] |
  | defect block length | a_def − 320 nm: 1.28 µm at 1.6 µm | [derived: the same struts]; 1.29 µm [read off Fig. 1(b)] |
  | a_def fabricated | 1.40, 1.45, 1.50, 1.55, 1.60, 1.65 µm | [read p.3] |
  | a_def simulated | 1400 to 1650 nm in 25 nm steps (eleven) | [read p.8, Fig. 7] |
  | w_def at other a_def | not stated | 500 nm [guess] |
  | taper | none: one defect cell between unchanged mirror cells | [read off Fig. 1(b), 7(b)] |
  | mirror cells per side | 10 | [read off Fig. 1(b), 7(b)] |
  | beam ends | a linear horn widening to the anchor: about 2.0 µm wide there, about 5.3 µm long, of which about 0.4 µm lies outside the PML | [read off Fig. 7(b) at 1200 dpi, 94 px/µm: ±0.3 µm] |
  | model between the PMLs | 23.5 µm: 21.6 µm of cells and about 0.95 µm of horn a side | [read off Fig. 7(b)] |
  | PMLs | about 7 µm a side | [read off Fig. 7(b), shaded] |
  | model width across the beam | about 4.2 µm | [read off Fig. 7(b)]; the SEM's trench about 4.1 µm [read off Fig. 2(b), 92.5 px/µm] |
  | gates in the model | trapezoids from the domain's edges toward the beam: 0.51 µm wide at the edge, 1.57 µm at the tip (the tip's corners on the defect cell's boundaries: tip width = a_def), about 1.7 µm long | [read off Fig. 7(b): ±0.05 µm] |
  | gate tip to defect | 0.13-0.18 µm in the model; about 0.2 µm in the SEM (tip to tip 0.91 µm, defect 0.52 µm wide) | [read off Fig. 7(b); read off Fig. 2(b)]; "within 200 nm of the defect" [read p.2] |
  | gates of the device | about 0.55 µm wide at the trench edge, 1.5 µm at the tip, suspended about 1.6 µm past the edge | [read off Fig. 2(b): ±0.1 µm] |
  | gate thickness | not stated | 200 nm, as the wiring [guess] |

- **Electrical.**
  - The gates sit at ±Y on the two nodes of the SQUID-array resonator: the field at the defect is along crystal Y,
    in-plane across the beam. Modes whose polarization P ~ e S is "predominantly aligned in-plane in the direction
    perpendicular to the lattice" couple [read p.2]. Six cavities in parallel on the same nodes [read p.3].
  - L_r ~ 11 nH (17 SQUIDs, from the normal-state resistance), C_r = 33 fF in all (gates, wiring, surroundings;
    about 10 fF the flux line), Z_r = √(L_r/C_r) ~ 580 Ω, ω_r,max/2π = 8.31 GHz, χ/2π ~ −2.0 ± 0.1 MHz [read p.2-5];
    1/(2π√(11 nH · 33 fF)) = 8.35 GHz and √(L/C) = 577 Ω [derived].
  - Mechanics: PMLs at the clamps, "including their clamping to the Si substrate" [read p.8]. The electrostatic
    boundaries (terminal or ground, air box, whether the substrate is in) are not stated.
- **Methods.**
  - Localization: "mechanical energy stored in the defect site" over "the total energy stored in the mode"; above
    0.3 counts as localized [read p.8, Fig. 7 caption]. "Correct polarization" (filled squares) is not defined
    numerically [read p.8-9].
  - g: "Following a procedure described in Ref. [16], we numerically calculate the electromechanical admittance
    function Y_m(ω) seen at the electrical terminals of a single phononic cavity [28] and generate an effective
    circuit using Foster synthesis [29]" [read p.5]. Ref. 16 is Arrangoiz-Arriola & Safavi-Naeini, PRA 94, 063864
    (2016), [doi 10.1103/PhysRevA.94.063864](https://doi.org/10.1103/PhysRevA.94.063864), read afterwards: its App. A
    takes the Foster network as the transmon node joined through C0 to a tank C1, L1, whose
    g = ½ √(ωΩ) C0 / √((C + C0)(C1 + C0)); for C1 ≫ C0 that is the g of a series (motional) branch with
    C_m = C0²/C1.
  - Which capacitance normalises g in the PRX (33 fF; with the other cavities' C0 in parallel?) is not stated:
    33 fF [guess].
  - Measured g and γ: a fit of S11 = −1 + 2η_e χ_r / (1 + C χ_m χ_r), C = 4g²/(κγ) (Eq. 2, App. A) [read p.4,
    p.6-7].
- **Simulated targets.**

  | Quantity | Value | Structure | Source |
  | --- | --- | --- | --- |
  | complete gap | 6.394-6.539 GHz | mirror cell | [read off Fig. 1(a): grey box, 2.2 MHz/px, ±5 MHz] |
  | second, narrower complete gap | 6.106-6.150 GHz | mirror cell | [read off Fig. 1(a)]; Fig. 7(a) shades both as complete: 6.104-6.153 and 6.391-6.546 GHz [read off Fig. 7(a): ±3 MHz] |
  | partial gap | 6.546 GHz to above 6.65 GHz (the plot's edge) | mirror cell | [read off Fig. 7(a), light grey] |
  | gap size | "< 5% of its center frequency" | | [read p.7] |
  | bands at Γ | 5.52, 5.55, 5.60, 5.70, 6.07, 6.35, 6.55, 6.86, 7.46, 7.65, 7.69, 7.80 GHz | mirror cell | [read off Fig. 1(a): ±0.01 GHz] |
  | bands at X | 5.97 (two or three bands meet), 6.32, 6.39, 6.91, 6.96, 7.07, 7.64, 7.76, 7.98 GHz | mirror cell | [read off Fig. 1(a): ±0.01 GHz] |
  | localized mode | 6.48 GHz | cavity of Fig. 1(b), a_def 1.6 µm, w_def 500 nm | [read p.2] |
  | mode 2 (localized, correct polarization) | 6.455 ± 0.003 GHz, g2/2π = 2.2 MHz | cavity with gates, a_def 1600 nm | [read off Fig. 7(a); g read Fig. 7(b), p.8] |
  | mode 1 (localized, wrong polarization) | 6.527 ± 0.003 GHz, g1/2π = 220 kHz | the same | [read off Fig. 7(a); read Fig. 7(b)] |
  | mode 3 (delocalized, correct polarization) | 6.32-6.33 GHz, g3/2π = 380 kHz | the same | [read off Fig. 7(a); read Fig. 7(b)] |
  | other localized modes of correct polarization | 6.417 (1400 nm), 6.405 (1425 nm), about 6.495 (1575 nm), 6.421 GHz (1625 nm) | cavities | [read off Fig. 7(a): ±5 MHz] |
  | of the fabricated set | only 1400 and 1600 nm give a localized mode of correct polarization | | [read p.9] |
  | g | 1.5-2.5 MHz "for localized modes of the correct polarization", the six fabricated geometries | cavity and gates, admittance | [read p.5, p.8] |
  | C_r | 33 fF | circuit electrostatics | [read p.3] |

  6.48 GHz (Fig. 1(b)) and 6.455 GHz (Fig. 7(a)) are the same a_def 25 MHz apart: Fig. 1(b) is perhaps a model
  without gates or substrate [guess].
- **Measured.**
  - ω_m/2π = 5.9754 GHz, g/2π = 1.65 ± 0.07 MHz, γ/2π = 220 ± 70 kHz, Q_m ~ 3e4 [read p.4-5] (Fig. 6: 27.6k, error
  bar 18.5k to above 35k [read off]). Cooperativity C ~ 4.5 on resonance [read p.5]. Neighbouring modes 50 MHz below
  and 250 MHz above [read p.5].
  - The other eight fitted modes (f, Q, g/2π): 6.09 GHz, 23.6k, 0.38 MHz; 6.21, 11.7k, 0.45; 6.25, 4.7k, 0.61; 6.27,
    21.2k, 0.20; 6.285, 9.7k, 0.58; 6.29, 13.1k, 0.41; 6.40, 3.7k, 0.70; 6.48, 8.0k, 0.33 [read off Fig. 6: ±0.01
    GHz, ±0.5k, ±0.03 MHz].
  - Resonator: κ/2π = 11 MHz, κ_e/2π = 6.3 MHz at 5.90 GHz; ω_r,max/2π = 8.31 GHz [read p.4].
  - Which cavity holds the 5.9754 GHz mode is not known. It lies 0.4-0.5 GHz below the simulated localized modes and
    below the simulated gap; the paper does not reconcile this.
- **Missing or ambiguous.**
  - The mirror block's width (0.69-0.73 µm read): ±20 nm moves band edges near 6.4-6.5 GHz by tens of MHz, against a
    gap 145 MHz wide. The most important guess.
  - Whether 320/240 nm, 500 nm and 1.6 µm are top, bottom or mid-plane values: the outlines differ by 17-20 nm a
    side; about 1 % in frequency.
  - The fillets (read only), the film (224 nm modelled, about 200 nm fabricated; every frequency scales with it), the
    LiNbO3 constants (literature sets differ by 1-2 % in frequency and more in coupling).
  - The gates: thickness, conductor or elastic Al, air box, substrate in the electrostatics. g depends on the gap
    (150-200 nm) and on the normalising capacitance (33 fF assumed; six cavities in parallel add their C0).
  - Horn, anchor and PML only read off Fig. 7(b): Q and the delocalized modes, hardly the localized frequency.
  - w_def at a_def ≠ 1.6 µm; the "correct polarization" criterion.
  - No mirror symmetry to use in a model: X-cut with Z along the beam and the sidewalls break z → −z.
- **First target**: the mirror cell's complete gap, 6.394-6.539 GHz, and its bands at Γ and X.

### Jiang et al., Optica 6, 845 (2019), [doi 10.1364/OPTICA.6.000845](https://doi.org/10.1364/OPTICA.6.000845)

For `benchmarks.jiang2019`. Zotero F7RFG5WV: main text TIJAJLSQ (9 pages, p.1 = Optica 845), Supplement 1 WIPYEZHV
(12 pages, S-p.N). Supplement Table S1 only defines the symbols of the thermal relaxation (S-p.5); it has no geometry.

- **Device.** A 1D optomechanical-crystal nanobeam in 300 nm LiNbO3 on Si (released), elliptical holes and a
  sinusoidally modulated outer edge; a smooth taper from the mirror cells to a central defect holds a ~194-200 THz
  quasi-TE optical mode and a ~2 GHz breathing mode. Each beam ends in 1D phononic shields anchoring it to four round
  anchors; two beams are side-coupled to a central optical "reflector" waveguide with a tapered fibre coupler. Al
  electrodes (100 nm) on the shields at both ends apply a field along the beam [read p.2-3, Fig. 1(i); S-p.7]. Many
  copies with the beam turned by φ in the plane, on X- and Y-cut [read p.3; S-p.1-2].
- **What they simulated** (their ref. 45): the mirror cell's optical bands (Fig. 1(c)) and mechanical
  bands by y-symmetry (Fig. 1(d)); the shield cell's bands with its Al (Fig. 1(e)); the whole beam's TE mode (Fig.
  1(g)) and breathing mode (Fig. 1(h)) with Q_opt, V, ω_m, m_eff, x_zp [read p.2-3]; g0 (photoelastic and moving
  boundary) against φ on X- and Y-cut (Fig. S3) [S-p.2]. No piezoelectric or microwave simulation: γ_e and the
  microwave g are measured.
- **Materials.**
  - LiNbO3 on Si (LNOS), t = 300 nm, thinned from about 500 nm by Ar milling [read p.2-3].
  - Sidewalls: holes θ_in ~ 22°, outer edge θ_out ~ 11°, "from the vertical direction" [read p.2].
  - φ is the angle from crystal Z to the global x (the beam) on both cuts. The g0 device is X-cut, φ = 135°; the
    piezo-drive device of Fig. 4 Y-cut, φ = 0 [read p.2, p.3, p.6].
  - Rotations, global ← material [read S-p.1, Eqs. S1-S2; the PDF text is garbled and the layout was reconstructed
    from it: check against the PDF]: R_LNX(φ) = [[0, sin φ, cos φ], [0, −cos φ, sin φ], [1, 0, 0]],
    R_LNY(φ) = [[−sin φ, 0, cos φ], [cos φ, 0, sin φ], [0, 1, 0]]; Euler z-x-z (φ − π/2, −π/2, −π/2) for X-cut and
    (φ − π/2, −π/2, π) for Y-cut. X-cut 135° puts the beam along (Y − Z)/√2 with z = crystal X [derived from S1].
  - Al t_m = 100 nm on the shields and electrodes [read p.2].
  - Photoelastic constants: Andrushchak et al., J. Appl. Phys. 106, 073510 (2009) (their ref. S2), tensor form S61,
    rotated forms S62-S118 [read S-p.2, S-p.10-12]; no values printed (Sarabalis 2020's Table I lists Andrushchak's).
  - Optics: n = √ε_LN = 2.2, isotropic, for the moving boundary; for the photoelastic term the anisotropic ε rotated
    (S4: ε_11 + Δ_eo cos²φ, ...), ε_o and ε_e not given [read S-p.1-2].
  - Elastic, piezoelectric constants and density: not given (the software's library presumably).
- **Cells** (Fig. 1(a)): a along x (the beam); h_x, h_y the full axes of the elliptical hole; w1 the **largest** outer
  width, at the cell's centre over the hole; w2 the **smallest**, at the cell's boundary; between them the edge is a
  sinusoid of one period per cell, "to realize a larger airhole" [read p.2; read off Fig. 1(a), the (g) outline at
  1200 dpi]. Which face (top, bottom, mid-plane) the widths are on: not stated.

  | | a | w1 | w2 | h_x | h_y | t |
  | --- | --- | --- | --- | --- | --- | --- |
  | mirror (nm) | 558 | 1247 | 919 | 330 | 859 | 300 |
  | defect (nm) | 450 | 1247 (constant) | 1092 | 334 | 811 | 300 |

  [read p.2, Fig. 1(f) caption]
- **Taper** (Fig. 1(f)): 25 cells, i = −12 ... 12, ±12 the mirror cell and 0 the defect. All four parameters follow
  p(i) = p_mirror + (p_defect − p_mirror) cos²(πi/24) [derived: fit to the values below, residual < 3 nm]. Read off
  Fig. 1(f) (463 px/µm; circles and squares ±2 nm, triangles ±3 nm after correcting their centroid by 9 nm; the a
  read-offs carried a uniform +2 nm offset against the text's end values and were shifted), symmetric:

  | i | ±12 | ±11 | ±10 | ±9 | ±8 | ±7 | ±6 | ±5 | ±4 | ±3 | ±2 | ±1 | 0 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | a (nm) | 558 | 556 | 551 | 542 | 530 | 518 | 504 | 491 | 478 | 467 | 459 | 452 | 450 |
  | w2 (nm) | 919 | 923 | 932 | 946 | 964 | 984 | 1006 | 1027 | 1047 | 1064 | 1079 | 1088 | 1092 |
  | h_y (nm) | 859 | 857 | 854 | 851 | 847 | 841 | 835 | 828 | 823 | 817 | 813 | 811 | 811 |
  | h_x (nm) | 330 | 331 | 331 | 331 | 331 | 331 | 333 | 333 | 333 | 333 | 334 | 334 | 334 |

  - The whole beam: not stated. About 35 µm between the two shields in the SEM [read off Fig. 1(i), 22 px/µm: ±1
    µm], so about 40 mirror cells besides the 25 of the taper, about 20 a side [derived: (35 − 12.6) µm / 0.558 µm;
    ±3 cells]. Fig. 1(g, h) show only the 25 taper cells.
  - The breathing mode is the Γ-point band of the mirror cell [read p.2].
- **Shield** (Fig. 1(b)): period 1000 nm along y (across the beam); block w1x = 600 nm along x, w1y = 650 nm along y;
  connector w2 = 50 nm; 100 nm Al over block and connector [read p.2]. The SEM shows about 0.58 × 0.64 µm, the axes
  perhaps swapped [read off Fig. 1(i), 440 px/µm: ±0.03 µm], and a connector about 70 nm wide with its Al [read off].
  Walls drawn as trapezoids, angle not stated (11° as the beam's [guess]). About 5-6 cells per shield [read off Fig.
  1(i), uncertain]. The crystal orientation of Fig. 1(e): not stated.
- **Optics around it**: reflector waveguide and coupler not dimensioned; beam-to-reflector gap not stated.
- **Electrical**: Al electrodes "on both ends of the nanobeam" to a 50 Ω line (wire bonds), d_metal ~ 22 µm edge to
  edge, field along the beam, the drive in the "nanobeam mirror cell region" [read p.6; S-p.7]; with a ~35 µm beam
  the Al reaches about 6 µm onto each end [derived, uncertain]. Not simulated.
- **Methods.**
  - g0 = g0,PE + g0,MB, normalised to x_zp. g0,PE = −(ω_c/2) ∫ E·(dε/dα)·E dV / ∫ E·D dV with
    dε_ij/dα = −ε_ik ε_lj p_klmn S_mn / ε0 (isotropic: −ε0 n⁴ p_ijmn S_mn) [read S-p.2, Eq. S5].
    g0,MB = −(ω_c/2) ∮ (Q·n)(Δε |E_∥|² − Δ(ε⁻¹) |D_⊥|²) dS / ∫ E·D dV, Δε = ε_LN − ε_air,
    Δ(ε⁻¹) = ε_LN⁻¹ − ε_air⁻¹, n pointing into the air, LiNbO3 isotropic with n = 2.2 [read S-p.2, Eq. S6].
  - "We assume same mode profiles for different φ as a first-order approximation": only p and ε turn [read S-p.2].
    Which φ and cut the profiles are from is not stated; the design was optimised for Y-cut φ = 0 [read S-p.2].
  - The dominant term is p'_22 S_yy E_y²; max p'_22 = (p11 + p33 + p13 + p31)/4 + p44 − (p14 + p41)/2 ~ 0.3 at X-cut
    φ = 135° [read S-p.2].
  - The defect was optimised genetically, maximising g0 min(Q, Q_th)/Q_th with Q_th = 1e7 [read p.2].
  - No electro-optic simulation: the EO sideband is a measured background, H_EO = ħ (dω/dV) V a†a [read p.6; S-p.8].
  - Microwave coupling from measurement: γ_e = n_coh γ_tot² / (4 Ṅ) (S48), g = √(γ_e ω_m Z_c/Z0) / 2 (S51) [read
    S-p.7-8]; γ_e/2π = 8.8 mHz, f_m = 1.8 GHz and Z_c = Z0 give g/2π = 2.0 kHz [derived].
- **Simulated targets.** Fig. 1(c-h) and the 2.1 GHz, 645 fg, 2.48 fm almost certainly belong to Y-cut φ = 0, the only
  orientation of these cuts with an exact y mirror ("design only optimized for φ = 0 on LNY") [derived].

  | Quantity | Value | Structure | Source |
  | --- | --- | --- | --- |
  | optical TE gap at X | 30 THz around 194 THz; 179.1-208.7 THz | mirror cell | [read p.2; read off Fig. 1(c): ±0.3 THz] |
  | mechanical partial gap, y-symmetric | 1.48-2.17 GHz | mirror cell | [read p.2]; 1.481-2.162 [read off Fig. 1(d), 6.5 MHz/px] |
  | bands at Γ, y-symmetric (red) | 1.06, 2.25, 2.41, 2.94, 3.70, 4.57, 4.76 GHz | mirror cell | [read off Fig. 1(d): ±0.01 GHz] |
  | bands at X, y-symmetric | 1.10, 1.27, 1.48, 2.22, 2.73, 2.84, 3.94, 4.35, 4.94 GHz | mirror cell | [read off Fig. 1(d)] |
  | bands at Γ, y-antisymmetric (blue) | 0.94, 2.36, 4.09, 4.48, 4.55, 4.93 GHz | mirror cell | [read off Fig. 1(d)] |
  | bands at X, y-antisymmetric | 1.50, 1.58, 2.04, 2.96, 3.27, 3.79, 3.90, 4.72 GHz | mirror cell | [read off Fig. 1(d)] |
  | shield, complete gap | 1.65-2.33 GHz (Al included) | shield cell | [read p.3]; 1.652-2.340 [read off Fig. 1(e)] |
  | shield bands at Γ | 0.88, 1.21, 1.65, 2.34, 2.80, 3.00 GHz | shield cell | [read off Fig. 1(e)] |
  | shield bands at X | 0.19, 0.26, 0.47, 0.52, 0.56, 1.26, 1.61, 2.78, 2.85 GHz | shield cell | [read off Fig. 1(e)] |
  | optical mode | ω_c/2π ~ 200 THz; Q_rad ~ 4e6; V ~ 0.2 (λ/n)³ | whole beam | [read p.2]; dashed line at 200.2 THz [read off Fig. 1(c)] |
  | breathing mode | ω_m/2π ~ 2.1 GHz; m_eff ~ 645 fg; x_zp ~ 2.48 fm | whole beam | [read p.2]; x_zp agrees with 2.1 GHz and 645 fg [derived] |
  | breathing line in Fig. 1(d, e) | 1.90 GHz | | [read off]; **conflicts with the text's 2.1 GHz** |
  | g0 against φ, X-cut | 222 kHz at 135° (PE 210, MB ~10.5); 125 kHz at ~60°; 73 kHz at 90° (PE 62); 24 kHz at 0° (PE −35) | whole beam, fixed mode profiles | [read off Fig. S3(a): ±3 kHz] |
  | g0 against φ, Y-cut | 169 kHz at ~50° (PE 157); 153 kHz at ~130° (PE 140); 72 kHz at 90° (PE 61); 30 kHz at 0° (PE −40) | whole beam | [read off Fig. S3(b): ±3 kHz] |
  | g0,MB | ~+10.5 kHz at every φ (by construction) | | [read off Fig. S3] |
  | p'_22 | max ~0.30 at X-cut 135°; Y-cut max ~0.23 at 50° and 135°; X-cut 90° ~0.12 | | [read S-p.2; read off Fig. S2] |
  | mirror gap drawn in Fig. 4 | 1.38-2.02 GHz (grey; differs from Fig. 1(d), unexplained) | | [read off Fig. 4(a, b): ±0.01 GHz] |

- **Measured.**

  | Quantity | Value | Device | Source |
  | --- | --- | --- | --- |
  | optical Q | loaded 2.5e5, intrinsic 3.5e5, κ/2π ~ 776 MHz; λ ~ 1531.6 nm | X-cut 135° | [read p.3; read off Fig. 2(b): ±0.2 nm] |
  | g0/2π (backaction) | 128 kHz (room temperature), 92 kHz (low temperature); 108 kHz without shields | X-cut 135° | [read p.5] |
  | g0/2π (EIT) | 127 ± 9 kHz (high n_c), 96 ± 10 kHz (low n_c) | | [read p.6] |
  | γ_i/2π | 513 kHz (RT), 109 kHz (LT), 284 kHz without shields; Q_m 3500 (RT), 17000 (LT) | | [read p.5] |
  | g0 against φ | generally about 50 % below the simulated; largest at X-cut 135°; Y-cut largest near 45° and 135° | | [read S-p.2, Fig. S4] |
  | best Q_m | 37000, cryogenic, Y-cut φ = 0 | | [read S-p.2] |
  | localized modes near the upper gap edge | 1.80, 1.89, 1.97 GHz | Y-cut φ = 0 | [read off Fig. 4(b): ±2 MHz] |
  | γ_e/2π | 8.8 ± 0.56 mHz; η ~ 1e-8; g/2π ~ 2 kHz for Z_c = 50 Ω | the ~1.80 GHz localized mode (Fig. S8's axis 1.800-1.803 GHz), probably the Fig. 4 device [derived, ambiguous] | [read p.7; S-p.8] |

- **Missing or ambiguous.**
  - 2.1 GHz (text, consistent with x_zp) against the 1.90 GHz line and the measured 1.80-1.97 GHz: report both, tune
    to neither.
  - The face of the widths: with 22° and 11° walls over 300 nm the hole and the edge move 121 nm and 58 nm from top
    to bottom [derived: 300 nm × tan], large against the taper's 50-170 nm changes; frequency and g0 at the 5-10 %
    level.
  - The sinusoid's form, e.g. w(x) = (w1 + w2)/2 − (w1 − w2)/2 cos(2πx/a) with x from the cell's centre: implied by
    "sinusoid-shaped", not written [guess].
  - Mirror cells per side (~20 from the SEM) and the termination at the shields: optical Q, hardly ω_m or g0.
  - LiNbO3 elastic and piezoelectric constants, ε_o and ε_e; Andrushchak's photoelastic set, whose uncertainties the
    authors call "considerable". The fixed mode profile of the φ sweep. The shield: axes possibly swapped, walls,
    orientation.
- **First target**: the mirror cell's mechanical bands, Y-cut φ = 0, gap 1.48-2.17 GHz.

### Jiang et al., Nat. Commun. 11, 1166 (2020), [doi 10.1038/s41467-020-14863-3](https://doi.org/10.1038/s41467-020-14863-3)

For `benchmarks.jiang2020`. Zotero YDIRN9Y5: main text 536RBX2A (7 pages, p.1 = article page 1), Supplementary
Information HZPWFUMS (14 pages, S-p.N). The IDT and waveguide design is their ref. 33, Dahmani et al. 2020 (next
section), which describes another transducer; the IDT geometry here is from the SEM only.

- **Device.** An IDT on a suspended LiNbO3 slab launches the second-order horizontal-shear mode (SH2); a linear horn
  turns it into the first-order longitudinal mode (L1) of a 1.3 µm wide waveguide, which bends (radius 30 µm) and
  runs into the OMC, where the periodic modulation is "smoothly ramp[ed] on" to the mirror cell. The OMC is Jiang
  2019's ("identical OMC geometry and orientation", ref. 27), side-coupled to a reflector waveguide with an edge
  coupler [read p.2, p.3-4]: X-cut, φ = 135°, t = 300 nm [derived from Jiang 2019].
- **What they simulated** (their ref. 35), separately, no whole device:
  - the IDT-to-waveguide taper's displacement (Fig. 1(b)) and the IDT's efficiency per waveguide mode with an added
    loss Q_i = 800 (Supp. Note 2, Supp. Table 1) [read p.2; S-p.3];
  - the OMC's optical mode and its mechanical mode leaking into the waveguide (Fig. 1(c)): γ_e/2π ~ 460 kHz, 64 % into
    L1 [read p.2];
  - the bands of four cells along the waveguide-to-OMC linear taper (Supp. Fig. 1) [S-p.3];
  - the decomposition of the IDT's output and of the OMC's leakage onto waveguide modes (Supp. Table 1) [S-p.3].
- **Materials.** X-cut thin-film LiNbO3 on Si; thickness not stated here (the OMC is Jiang 2019's, 300 nm) [read p.2;
  derived]. In the SEM crystal X is out of plane, Y roughly along the IDT axis, Z in plane [read off Fig. 1(a) axis
  triad, tilted: ±10°]: the IDT axis along Y (φ = 90°), the fingers along Z [read off, uncertain; "both the IDT and
  the OMC have optimal orientations", p.2]; the OMC at φ = 135°, so a 45° bend between them [derived; not stated].
  Sidewalls not stated (Jiang 2019's 22° and 11° [guess]). Al thickness not stated. The IDT model's loss tan δ is set
  to Q_i = 800 "to roughly match the simulated and measured peak conductance" [read S-p.3]. LiNbO3 constants not
  given.
- **Geometry.**

  | Item | Value | Source |
  | --- | --- | --- |
  | IDT pitch a | ~2.68 µm, chosen to match the IDT and OMC frequencies | [read p.2] |
  | finger spacing | ~1.3 µm centre to centre: two fingers per pitch (single-electrode IDT) | [read off Fig. 1(a) zoom, 89 px/µm, tilted: ±0.15 µm] |
  | finger width | ~0.6 µm (metallization ~0.45-0.5) | [read off Fig. 1(a) zoom: ±0.1 µm] |
  | finger pairs | not stated; the IDT about 75 µm long, about 28 periods | [read off Fig. 1(a) overview, 9.4 px/µm: ±10 %] |
  | slab width | not stated; ~2.5-3 µm | [read off Fig. 1(a) zoom against the 1.3 µm waveguide: ±0.5 µm] |
  | bus bars | Al along both edges of the slab, fingers alternating | [read off Fig. 1(a)] |
  | horn | linear, ~9-10 µm from the slab's width to 1.3 µm | [read p.2; length read off Fig. 1(a) zoom, 48.5 px/µm: ±1.5 µm] |
  | waveguide width | 1.3 µm | [read p.2] |
  | bend radius | 30 µm | [read p.2] |
  | waveguide-to-OMC taper | "linear taper"; four cells shown (first taper cell, two between, mirror); the number of taper cells not stated | [read S-p.3] |
  | OMC | Jiang 2019's cells and cos² taper; mirror cells on the waveguide side and the free side not stated | [derived] |
  | reflector, edge coupler | not dimensioned; fibre-to-chip ~65 % | [read p.2] |

- **Electrical.** The IDT is driven from 50 Ω through a calibrated probe, S11 on a VNA, one port [read p.3]; which bus
  is ground not stated. The IDT model's boundaries (PML, length modelled, clamping) not stated; "clamping" loss is
  part of the dissipated power [read S-p.3].
- **Methods.**
  - IDT efficiency η per waveguide mode: power in that mode over the total dissipated in the IDT (material loss and
    clamping) [read S-p.3]. T_b-µ: outgoing waveguide power over incident microwave power, with 31.6 % of the
    incident power absorbed [read S-p.4].
  - γ_e: a leaky-mode simulation of the OMC with the waveguide, decomposed after the bend [read p.2; S-p.3].
  - Three-mode model: γ = 4 g_bc² κ_c,e / κ_c², reduced by 1/(1 + 4Δ_bc²/κ_c²) for an IDT-OMC detuning Δ_bc (S18)
    [read S-p.2].
  - Coupling to a resonator, estimated: g ~ √(γ ω_m Z_c/Z0)/2 = 2π × 2.3 MHz for Z_c ~ 300 Ω [read p.6]; γ/2π = 1.9
    kHz and f_m = 1.85 GHz give 2π × 2.3 MHz [derived].
  - g0 not simulated here (measured by backaction and conversion). No electro-optic simulation (S_eo is a background
    measured with the VNA's output on 50 Ω) [read p.5].
- **Simulated targets.**

  | Quantity | Value | Structure | Source |
  | --- | --- | --- | --- |
  | OMC → waveguide leakage | γ_e/2π ~ 460 kHz | OMC and waveguide | [read p.2] |
  | leakage by waveguide mode | L1 64.1 %, SH1 28.0 %, A2 5.4 %, SH0 2.0 %, A1 0.1 %, A0 0.2 %, L0 < 0.1 % | OMC and waveguide, after the bend | [read S-p.3, Supp. Table 1] |
  | IDT → waveguide, mode shares | L1 74.6 %, SH1 < 0.01 %, A2 4.37 %, SH0 < 0.01 %, A1 17.9 %, A0 0.4 %, L0 2.7 % | IDT, horn, waveguide | [read S-p.3, Supp. Table 1] |
  | IDT efficiency η | L1 0.6 %, A2 0.04 %, A1 0.14 %, L0 0.02 %, others ~0; total 0.8 % (99.2 % lost to material loss and clamping) | IDT, Q_i = 800 | [read p.2; S-p.3] |
  | T_b-µ | L1 0.19 %, A2 0.013 %, A1 0.044 %, L0 0.006 % | IDT, 31.6 % absorbed | [read S-p.3-4] |
  | breathing line in the taper bands | 1.851 GHz | all four taper cells | [read off Supp. Fig. 1 dashed line, 390 px/GHz: ±3 MHz]; equals the measured frequency, simulated or not not stated |
  | mirror cell (X-cut 135°), bands at Γ | 0.85, 0.92, 2.02, 2.11, 2.39, 2.57, 3.19 GHz | mirror cell | [read off Supp. Fig. 1 right panel: ±0.01 GHz] |
  | the same, at X | 0.98, 1.12, 1.32, 1.39, 1.43, 1.85, 2.14, 2.50, 2.60, 2.71, 2.99, 3.43 GHz | mirror cell | [read off Supp. Fig. 1 right panel] |
  | window at X | no band between 1.43 GHz (top of the lower bands, at X) and 1.85 GHz (the red band's minimum, at X), but the L1 band (red, "semi-asymmetric"), which crosses 1.85 GHz at ka/π ~ 0.40 | mirror cell | [read off Supp. Fig. 1: the arrow ±0.02 in ka/π] |

- **Measured.**

  | Quantity | Value | Source |
  | --- | --- | --- |
  | optical | κ/2π = 1210 ± 40 MHz, κ_e/2π = 800 ± 30 MHz, Q = 1.6e5, Q_i = 4.7e5; λ ~ 1541.06 nm | [read p.3; read off Fig. 2(b): ±0.01 nm] |
  | IDT | peak conductance 1.9 mS, bandwidth B_IDT = 3.36 MHz; S11 dip −1.64 dB at 1.8425 GHz, baseline about −0.2 to −0.27 dB | [read p.3; read off Fig. 2(c), 25 px/MHz] |
  | breathing mode | ω_m/2π = 1.85 GHz (PSD peak 1.8508 GHz); satellites 1.8467 and 1.8541 GHz; γ/2π = 1.93 MHz | [read p.3; read off Fig. 2(c)] |
  | IDT-OMC mismatch | Δf = 8.3 MHz (~2.5 B_IDT) | [read p.5; read off Fig. 2(c)] |
  | g0/2π | 70 kHz (backaction); 84 kHz (from C0 of the efficiency fit) | [read p.3, p.5] |
  | C0 | 1.2e-5 (efficiency fit); 8.4e-6 (from g0, κ, γ) | [read p.5] |
  | γ/2π, mechanics to 50 Ω | 2.2 kHz (modulation), 1.9 kHz (conversion); η_m = 0.11 % and ~0.1 % | [read p.4-5] |
  | modulation | h = 1 at P = 0.58 µW; V_π = 24 mV (h_max 3.518 at 7.24 µW) | [read p.4; S-p.7] |
  | conversion | η ~ 1e-5 (red sideband, n_c ~ 500, 3.3 µW); 5.5 % (blue, 323 µW) | [read p.1, p.5] |

- **Missing or ambiguous.**
  - All of the IDT but the pitch: fingers, aperture, slab width, Al thickness, finger width, buses, anchoring. The
    conductance (1.9 mS) and the 0.8 % depend strongly on aperture and finger count. The film of the IDT slab and
    waveguide (300 nm as the OMC [guess]). Horn length and slab width read to ±15-20 %.
  - The waveguide-to-OMC taper (cell count and path) and the mirror cells between taper and defect: γ_e depends on
    both. The bend (45° derived) and whether it is in the leakage simulation ("decomposed after the curved
    waveguide").
  - Q_i = 800 is a fitting knob: the simulated η is not a parameter-free target.
  - The cell behind Supp. Fig. 1: its bands are the 2019 design's, coupled, about 7 % lower in frequency throughout.
    Jiang 2019's Fig. 4(a, b) shade the mirror cell's simulated gap at 1.38-2.02 GHz [read off, 213.6 px/GHz and
    1467 px/GHz: ±0.01 GHz], 0.93 times its Fig. 1(d)'s 1.48-2.17 GHz; what that simulation changed is not stated
    [derived].
- **First target**: the mirror cell's bands at X-cut 135°: the 1.43-1.85 GHz window at X and the L1 crossing at
  ka/π ~ 0.40.

### Dahmani et al., PR Applied 13, 024069 (2020), [doi 10.1103/PhysRevApplied.13.024069](https://doi.org/10.1103/PhysRevApplied.13.024069)

For `benchmarks.jiang2020` (`run_idt_cell`). Jiang 2020's ref. 33 for its IDT and waveguide design, not in Zotero when
the Jiang 2020 sheet was made; the numbers below were read afterwards.

- **A different transducer from Jiang 2020's**, which has a 2.68 µm pitch and launches SH2, converted to L1.
- The cell: a slab 3.4 µm wide of 300 nm X-cut LiNbO3 [read Fig. 1 caption]; shear-horizontal (SH) waves along
  crystal Y; "a 1.92-µm-pitch 100-nm-thick aluminum IDT with a duty cycle of 50%", the fingers ending 300 nm from
  400 nm-wide bus wires along the waveguide's edges [read Sec. II]; "1.9-µm-pitch" elsewhere in the text [read].
- Their S-matrix model scales LiNbO3's piezoelectric tensor from bulk by 0.67 and adds Q_i = 300 [read Sec. II];
  App. B does not say whether its k² uses the scaling.
- App. B (FEM, the unit cell at Γ): f_s = 1683 MHz (fingers shorted), f_p = 1795 MHz (open),
  k²_eff = π²/8 (f_p²/f_s² − 1) = 16.97 % (Eq. B3), C0 = 1.339 fF per period [read App. B].
- Not given: the wall angle, the bus wires' connection to the pads, and how App. B obtained C0 (from the
  susceptance near dc, so the slab's piezoelectric response is in it).

### Shao et al., Optica 6, 1498 (2019), [doi 10.1364/OPTICA.6.001498](https://doi.org/10.1364/OPTICA.6.001498)

For `benchmarks.shao2019`. Zotero 9IGPNEX5: main text (Optica pp. 1498-1505 = PDF pp. 1-8, cited p.149x) and
Supplement 1 (6 pages, S p.N). Figures measured on 600 dpi renders, the scale set by the electrode pitch (0.6 µm =
62.3 px) and checked against the 0.95 µm waveguide top.

- **Device.** A suspended X-cut LiNbO3 film; slots on both sides of a waveguide section make a free-standing acoustic
  resonator, driven by a 4-finger IDT, which modulates one arm of an MZI or part of a racetrack cavity [read p.1499].
- **What they simulated**: one 2D cross-section normal to the waveguide, the whole suspended 10 µm span with
  the rib and the four electrodes [read S p.1, Fig. S1(a); Fig. 2(b)]. "Optical and acoustic modes are simulated
  independently and the acousto-optic interactions are then calculated by the integral of acoustic and optical
  fields using corresponding nonlinear coefficient matrices" [read S p.1].
  - Optics: the fundamental TE and TM modes of the rib at 1550 nm [read S p.1, Fig. S1(b, c)].
  - Acoustics: piezoelectric eigenmodes, "strain, electric field, and the piezoelectric effect", 2D, no wavevector
    along the waveguide; modes at 1.55, 2.17, 2.40, 3.16 and 3.24 GHz [read S p.1; Fig. S2].
  - Δn per phonon split into moving boundary (MB), photoelastic (PE) and electro-optic (EO), then VπL (MZI) and g0
    (racetrack) [read S pp.1-3].
  - All of Table S1, its "AO cavity g0" column included, is of the MZI's geometry (0.95 µm waveguide, 0.6 µm pitch),
    though the racetrack has a 1.3 µm waveguide and a 0.86 µm pitch [derived: Fig. S2 and Fig. 2 show the same
    outline, top 0.96 µm, pitch 0.60 µm; nothing says a second geometry was simulated].
- **Materials.**
  - LiNbO3 0.8 µm, the rib etched 0.4 µm [read p.1499]; suspended, no substrate in the model (the SiO2 under the
    resonator removed by BOE) [read p.1500].
  - X-cut: crystal X = the simulation's +y (film normal), crystal Z = +x (in plane, across the waveguide, the
    acoustic direction), crystal Y = z (along the waveguide) [read Fig. 2(b) p.1500; "strain s_XX (or s_yy in the
    simulation coordinate)" p.1500; "acoustic wave propagating in the Z direction of the crystal" S p.2].
  - Photoelastic p at constant E (clamped): Weis & Gaylord (their ref. 25) and Marculescu & Hauret (ref. 39). EO r at
    constant strain: Weis & Gaylord [read p.1500; S p.2]. Andrushchak 2009 (ref. 24) only in the introduction. No
    values printed; elastic, piezoelectric and dielectric constants not stated (the software's library presumably).
  - IDT: 75 nm Au on 8 nm Cr [read p.1500], drawn 0.082 µm tall [read off Fig. 2(c): 8.5 px at 103.8 px/µm, ±0.01
    µm]; whether the metal has mechanics in the model not stated.
  - Air around the film for the field [read off Fig. 2(e), Fig. S2]; extent unknown.
- **Tensors as printed**, in simulation coordinates (Voigt 1 = x = crystal Z, 2 = y = crystal X, 3 = z = crystal Y)
  [read S p.2, Eqs. S4, S5]:
  - PE: dB1 = p33 s1 + p31 s2 + p31 s3; dB2 = p13 s1 + p11 s2 + p12 s3 + p14 s5; dB3 = p13 s1 + p12 s2 + p11 s3 − p14
    s5; dB4 = p66 s4 + p14 s6; dB5 = p41 s2 − p41 s3 + p44 s5; dB6 = p41 s4 + p44 s6 [derived: exactly the 3m matrix
    permuted (Z, X, Y) → (1, 2, 3), every entry checked].
  - EO: dB1 = r33 Ex; dB2 = r13 Ex − r22 Ez; dB3 = r13 Ex + r22 Ez; dB4 = −r22 Ey; dB5 = r51 Ez; dB6 = −r51 Ey. The 3m
    permutation gives dB6 = +r51 Ey [derived]: a typo or another ±Z convention; small for TE, which r33 Ex dominates.
  - r33 and p31 are named dominant for TE [read p.1500].
- **Geometry** (the cross-section in the x-y plane, z along the waveguide).

  | Quantity | Value | Source |
  | --- | --- | --- |
  | film | 0.8 µm | [read p.1499] |
  | etch depth (rib) | 0.4 µm nominal; the figure suggests a 0.43 µm rib on a 0.37 µm slab (±0.02) | [read p.1499; read off Fig. 2(c): 44.5 and 38.5 px at 103.8 px/µm] |
  | slab | 0.4 µm nominal | [derived: 0.8 − 0.4] |
  | waveguide top width | 0.95 µm (MZI and the model); racetrack 1.3 µm | [read Fig. 2 caption p.1500; p.1499] |
  | sidewall | 70° from horizontal | [read p.1499]; 71° [read off Fig. 2(c): 15 px run over 44.5 px rise] |
  | waveguide base | ≈1.25 µm | [derived: 0.95 + 2 × 0.4/tan 70°]; 130 px = 1.25 µm [read off] |
  | suspended span (the model's width) | 10 µm ("length of each acoustic resonator is 10 µm") | [read p.1499]; 1035.5 px = 9.98 µm [read off Fig. 2(c)] |
  | resonator along the waveguide | 100 µm ("width is 100 µm"); L_a = 100 µm in m_eff and VπL | [read p.1499; S p.3] |
  | film edges | free (the slots) | [read p.1499; Fig. 1(c)]; free in the model (Fig. S2's 3.24 GHz panel shows the end moving) |
  | waveguide centre | 2.49 µm from the left free edge | [read off Fig. 2(c): ±0.03 µm] |
  | IDT (the model's = the MZI's) | 4 electrodes, pitch 0.6 µm centre to centre, 0.3 µm wide: acoustic period 1.2 µm | [read p.1499; read off Fig. 2(c): pitch 62.3 px = 0.600 µm, width 31.5 px = 0.30 µm] |
  | electrode centres from the left edge | 5.63, 6.23, 6.84, 7.43 µm; the last to the right edge 2.54 µm | [read off Fig. 2(c): ±0.02 µm] |
  | waveguide base edge to the first electrode's edge | ≈2.36 µm | [read off Fig. 2(c)] |
  | electrode height | 0.083 µm (75 Au + 8 Cr) | [read p.1500] |
  | racetrack IDT (experiment only) | 4 electrodes, pitch 0.86 µm, 0.43 µm wide | [read p.1499] |
  | IDT aperture (along z) | 90 µm ("electrode width of 90 µm") | [read p.1499] |
  | racetrack share in the resonator | η_cav = 0.15 | [read S p.3] |

  The waveguide lies near one slot and the IDT near the other [read off Fig. 1(c) SEM; as Fig. 2].
- **Electrical.** The IDT is on the top face, driven from R_in = 50 Ω [read S p.3]. The electrodes' condition in the
  eigenmodes (grounded, floating, alternating terminals) is not stated; Fig. 2(e) and S2 show fields gathered at the
  electrodes, as metal boundaries of some kind would [read off]. No microwave cavity: the electrical side enters only
  as Q_m = 2000 and γ_e/γ = 0.15 ("corresponding to a −3 dB dip in S11") [read S p.3]; the main text says "coupling
  efficiency of 0.5".
- **Normalisation and formulas.**
  - The acoustic amplitude α is "defined by the maximum displacement" and "normalized to a single phonon occupation"
    by ħΩ = ½ m_eff Ω² α²; m_eff = L_a ∫_D ρ|Q|² dr / max_D |Q|², L_a = 100 µm [read S p.1, Eq. S1]. So
    α = √(2ħ/(m_eff Ω)) = 2 x_zpf [derived]: Δn0 is per displacement of 2 x_zpf, and a g0 of x_zpf is half Table S1's.
    VπL is consistent with this α (N phonons give √N α).
  - MB [read S Eq. S2]: Δn0,MB = −(n/2) ∮ (Q·n̂)(E*_∥ Δε E_∥ − D*_⊥ Δε⁻¹ D_⊥) dS / ∫ E*εE dr; n the "optical mode
    index", n̂ the outward normal, Δε = ε_LN − ε_air, Δε⁻¹ = ε_LN⁻¹ − ε_air⁻¹. The prefactor makes Δn = n Δω/ω with
    Johnson's sign.
  - PE [read S Eq. S3]: Δn0,PE = (ε0 n⁵/2) ∫ E*·[dB]·E dr / ∫ E*εE dr, [dB] the symmetric 3×3 of dB1..dB6 (dB6 at
    xy, dB5 at xz, dB4 at yz). n⁵ is n_mode⁵ as printed: Eq. S2 calls n "the optical mode index" and S3 uses the
    same n; physically it is n_mat⁴ n_mode (benchmarks.shao2019 has both, `prefactor`) [read; ambiguous]. The
    sign is + here, − in S2: only signs within a row mean something (the mode's sign is arbitrary).
  - EO: "of the same form of Eq. S3", dB from Eq. S5 with the mode's piezoelectric field [read S p.2]. Clamped p
    (constant E) and r (constant strain) avoid counting twice [read p.1500; S p.2].
  - Δn0,tot = Δn0,MB + Δn0,PE + Δn0,EO, signed [read S Eq. S6] [derived: the rows add up; TM 2.40 sums to 13.76 against
    the printed 13.72].
  - VπL = (λ / 2Δn0,tot) √(γ² ħ Ω_m R_in / (2γ_e)), γ = Ω_m/Q_m, Q_m = 2000, γ_e/γ = 0.15, R_in = 50 Ω, λ = 1550 nm
    [read S Eq. S10], from N_pn = (4γ_e/γ²) P_in/(ħΩ_m) and P_in = V_p²/(2R_in) [read S Eqs. S7-S9]. With λ = 1.55 µm
    the table's Δn gives every VπL to ≤ 0.8 %, and Vπ = VπL / 100 µm in every row [derived].
  - g0 = ω0 η_cav Δn0,tot / n, η_cav = 0.15 [read S Eq. S11]. The table's g0 implies n ≈ 1.84-1.99 (mean 1.89) at
    193.4 THz, or ≈1.95 at 200 THz: n is the mode's effective (phase) index, ≈1.9 [derived]. g0 is printed to one or
    two digits.
- **Table S1** [read S p.3, zoomed at 250 dpi]: Δn per phonon (×10⁻¹², amplitude 2 x_zpf), VπL in V·cm, Vπ in V for
  L = 100 µm, g0/2π in kHz (racetrack, η_cav = 0.15); all of the Fig. 2 geometry.

  | Optical | f (GHz) | Δn0,MB | Δn0,PE | Δn0,EO | Δn0,tot | VπL (V·cm) | Vπ (V) | g0 (kHz) |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | TE | 1.55 | 0.36 | 1.40 | 30.5 | 32.26 | 0.0692 | 6.92 | 0.5 |
  | TE | 2.17 | −0.84 | 1.11 | 71.43 | 71.70 | 0.0436 | 4.36 | 1.1 |
  | TE | 2.40 | −0.80 | −5.08 | 23.06 | 17.17 | 0.2009 | 20.1 | 0.27 |
  | TE | 3.16 | −3.07 | 41.68 | 26.38 | 64.99 | 0.0703 | 7.03 | 1.0 |
  | TE | 3.24 | −4.24 | 47.84 | 58.91 | 102.5 | 0.0454 | 4.54 | 1.6 |
  | TM | 1.55 | 4.19 | 24.29 | −8.79 | 19.69 | 0.113 | 11.3 | 0.3 |
  | TM | 2.17 | 8.39 | 67.97 | −24.03 | 52.33 | 0.0599 | 5.99 | 0.8 |
  | TM | 2.40 | 0.87 | 22.26 | −9.37 | 13.72 | 0.2505 | 25.1 | 0.2 |
  | TM | 3.16 | 15.09 | 42.06 | −4.28 | 52.87 | 0.0863 | 8.63 | 0.8 |
  | TM | 3.24 | 21.03 | 70.63 | −15.75 | 75.90 | 0.0616 | 6.16 | 1.2 |

  - The main text quotes the TE 3.24 GHz mode: g0 = 1.6 kHz, VπL = 0.045 V·cm [read p.1500]. Fig. S2 plots strain and
    field of the 1.55, 2.40 and 3.24 GHz modes; Fig. 2(d-g) s_yy, the field x component and the PE and EO Δn density
    of TE 3.24 GHz: s_yy under the rib is of one sign and so is the field, adding constructively [read p.1500].
  - The EO term changes sign between TE (+) and TM (−) in every mode.
- **Table S2** (racetrack, TE, from the measurement) [read S p.6]: ω0/2π = 200 THz (λ = 1574.9 nm in the main text,
  ≈190 THz); κ/2π = 95 MHz; 2κ_e/κ = 0.3; γ/2π = 1.28 MHz; 2γ_e/γ = 0.34; Ω_m/2π = 2.007 GHz; R_PD = 800 V/W;
  I_rec = 0.128 mW; R_load = 50 Ω; S21 = −7.5 dB; g0/2π = 1.1 kHz by Eq. S32,
  S21 = 8 g0² γ_e κ_e² R_PD² I_opt² / (ħ γ² Ω_m³ κ² R_load) with I_rec for I_opt [read S p.5] (κ_e = 0.15κ,
  γ_e = 0.17γ, rates in rad/s give 1.09 kHz [derived]). The measured 2.007 GHz mode is taken for the simulated TE
  2.17 GHz mode (g0 1.1 kHz); the gap is put down to "deviation in LN film thickness and etching depth" [read S p.5].
- **Measured, other.**
  - MZI (0.95 µm, 0.6 µm IDT): Vπ = 4.6 V at 3.33 GHz (S21 −17.4 dB) and 5.8 V at 2.24 GHz (−19.3 dB), with I_rec =
    0.25 mW and R_PD ≈ 800 V/W; VπL = 0.046 and 0.058 V·cm; acoustic Q up to 3600 near 3.27-3.28 GHz (Fig. 3(c)),
    f·Q > 10¹³ at 3.273 GHz; laser 1534 nm, fringe period ≈10 nm; resonances over 1.0-4.5 GHz, the IDT coupling
    largest near 3 GHz, 50 % (−3 dB S11 dip) [read p.1499, p.1501].
  - Racetrack (1.3 µm, 0.86 µm IDT): loaded optical Q 2.2e6 at 1574.9 nm (95 MHz); S21 = −7.5 dB near 2 GHz at I_rec =
    0.13 mW; effective Vπ = 0.77 V; g0 = 1.1 kHz, C0 = 4e-8, η = 0.0017 % at 1 mW (n_cav ≈ 4400); link gain 0 dB at
    1.572 GHz (50 mW on the PD, 0.55 A/W); a Brillouin-like peak at 3.85 GHz [read pp.1501-1502].
  - MIM profile at 2 GHz across x = −2...2 µm agrees with the simulation, qualitatively [read S Fig. S4].
- **Missing or ambiguous.**
  - The elastic, piezoelectric and dielectric constants and the p and r values used: only sources named. Weis &
    Gaylord's and Andrushchak's p differ by tens of % (Sarabalis 2020, Table I); Δn_PE and Δn_EO are linear in them,
    the frequencies move 1-3 % between sets.
  - The modes are standing Lamb-type waves of a 10 µm free plate with a rib: order and frequency follow the slab/rib
    split (0.4/0.4 nominal, 0.37/0.43 drawn), the edges and the electrodes' mass. Match the 2.17 GHz mode by shape
    (Fig. S2), not frequency; neighbours (2.17 against 2.40 GHz) differ 4× in Δn.
  - The electrodes' electrical condition (changes the field near the IDT, a little under the waveguide 2-3 µm away;
    EO dominates TE), the air's extent and outer condition, the metal's mechanics.
  - The optics: n_o, n_e at 1550 nm, air both sides, which n enters S2, S3 and S11 (the g0 check gives n ≈ 1.9); the
    scalar n⁵ against the exact −ε0⁻¹ ε·dB·ε (for TE ≈ n_e⁴, n_e ≈ 2.14): differ by (n_e/n)⁴-type factors, use the
    scalar form to compare.
  - −r51 in dB6 (3m gives +r51); α = 2 x_zpf (a factor 2 in g0 against the usual definition); ω0 for g0, 193 or 200
    THz (3 %).
- **First target**: TE 3.24 GHz (MB −4.24, PE 47.84, EO 58.91; VπL 0.0454 V·cm; g0 1.6 kHz), the mode of the main
  figure. Formula checks without FE: VπL, Vπ and g0 from Δn_tot (n ≈ 1.9).

### Sarabalis et al., APL Photonics 5, 086104 (2020), [doi 10.1063/5.0012288](https://doi.org/10.1063/5.0012288)

For `benchmarks.sarabalis2020`. Zotero DDT7QCCD. PDF p.1 is a cover page: article page 086104-N = PDF page N+1;
pages here are article pages. Figures rendered at 500-600 dpi and digitised by colour on calibrated axes: ±0.01
%-points on Fig. 2(a), ±0.2 %-points on Fig. 4(b), ±0.2 (W·m)^-1/2 on Fig. 3(b), unless noted.

- **Device.** X-cut LiNbO3 bonded to c-plane sapphire; an Al IDT launches surface waves (Rayleigh-like and leaky
  shear-horizontal, SH) normal to a LiNbO3 ridge waveguide, whose TE mode they modulate: a phase modulator [read
  p.1-2, Fig. 1(a)].
- **What they simulated** (their ref. 42):
  - the IDT unit cell, k²_eff(θx): "a thin, three-dimensional cross section of a finger pair with Floquet boundary
    conditions along the direction of propagation ŷ … We assume continuity along ẑ"; k²_eff "from the X-point
    solutions" with Ωs (shorted) and Ωp (open), Eq. 1 [read p.2, Fig. 2(a) caption]; for Λ = 8 µm on the 225 nm slab
    (Fig. 2(a)) and for 2 µm-pitch IDTs on 200 nm LiNbO3 (Fig. 4(b));
  - the slab's bands without electrodes at θx = 0 (Fig. 2(c)): Rayleigh guided at every K, SH leaving the sapphire's
    sound cone at 2.7 GHz [read p.3];
  - the driven IDT with its reflector, a thin cross-section with PMLs (Fig. 2(d)): G(ω), S11 and the transmission
    t_bµ by modal decomposition (Eq. 2) [read p.3];
  - the coupling g(θx): the ridge's TE mode and a "piezoelectric eigenmode" of an "extruded cross section of the
    waveguide" travelling across it, in a perturbative overlap (Eq. 3 = A4) [read p.3, Fig. 3(a)].
- **Measured**: k²_eff from S11 (Eq. 4) for θx = −90...90° in 10° steps; h_oa/(2√P) at seven angles, calibrated
  against an EOM, and g from it with the simulated |t_bµ| and √L divided out; the photoelastic constants refitted
  (App. B, Table I).
- **Materials.**
  - LiNbO3 525 nm as bonded, the ridge etched 300 nm: a 225 nm slab [read p.4]. A second batch is "200 nm-thick
    LN-on-sapphire" for the 2 µm-pitch IDTs [read p.4]; etched slab or whole film not stated.
  - X-cut: crystal X along x (the film's normal); the LiNbO3 Z in plane, along the sapphire's a axis [read p.4].
  - Sapphire: c axis normal to the wafer, a axis along the LiNbO3 Z; semi-infinite in the model (thickness not
    given) [read p.4]. Photoelastic constants of ruby, Waxler & Farabaugh (ref. 46) [read p.6]; elastic constants and
    index not stated.
  - Al electrodes 200 nm, on the 225 nm slab [read p.4]; constants not stated. Air above.
  - LiNbO3 photoelastic: Andrushchak et al. (ref. 39) bulk for the solid curves (Table I). Piezoelectric: d_YZY = 69
    pC/N in the simulation [read p.4]. Elastic, dielectric and the other piezoelectric constants not stated. For the
    moving boundary "LN is treated as an isotropic medium with a refractive index of 2.15" [read p.6].
- **θx** [read Fig. 1(a) p.2; derived]: x = film normal = crystal X, y = the wave's direction (across the waveguide),
  z = the waveguide's axis. Crystal Y is turned from ŷ toward ẑ by θx: Y = cos θx ŷ + sin θx ẑ,
  Z = −sin θx ŷ + cos θx ẑ. Checked: the text's p_yyyy maximum 0.30 at θx = −45° and p_yyyz extrema 0.127 at −18° and
  −0.135 at 32° [read p.4]; Andrushchak's tensor turned this way gives 0.304 at −44°, 0.127 at −18°, −0.135 at +32°,
  the other sense the mirror image [derived]. At θx = 0 the waves run along crystal Y, fingers and waveguide along Z.
  X → −X is a mirror of 3m: the sense of X does not matter.
- **Table I, photoelastic coefficients** [read p.7]; "…" held at bulk; the text gives 32 %, 70 % and 35 % for p33,
  p44, p41 [read p.5]:

  | | Andrushchak (bulk) | fit (thin film, from g) | fit/bulk |
  | --- | --- | --- | --- |
  | p11 | −0.021 ± 0.018 | … | |
  | p12 | 0.060 ± 0.019 | … | |
  | p13 | 0.172 ± 0.029 | … | |
  | p31 | 0.141 ± 0.017 | … | |
  | p33 | 0.118 ± 0.020 | 0.038 | 0.32 |
  | p14 | −0.052 ± 0.007 | … | |
  | p41 | −0.109 ± 0.017 | −0.038 | 0.35 |
  | p44 | 0.121 ± 0.019 | 0.085 | 0.70 |

  The fit [read App. B p.7]: g = |A p + b| is linear in p (A and b by FEM); first an L1-regularised fit,
  min ‖|Ap + b| − g‖ + λ‖p − p0‖₁, on 14 points (2 modes × 7 angles); then p33, p44 and p41 alone, unregularised.
  The signs of p14 and p41 are opposite to Krupych's in Part 1 (+0.057, +0.051, with c14 > 0) [derived: compared]:
  a sign convention not settled here.
- **Geometry.**

  | Quantity | Value | Source |
  | --- | --- | --- |
  | LiNbO3 | 525 nm; ridge etch 300 nm (Ar ion, HSQ mask); slab 225 nm | [read p.4] |
  | ridge width | 1.25 µm (Fig. 1(b) label) | [read p.4]; top ≈1.27, base ≈1.38 µm in Fig. 3(a) [read off at 1200 dpi: ±0.05 µm, scale from the 525 nm height], so 1.25 µm is probably the top |
  | sidewall | not stated; ≈75-80° | [read off Fig. 3(a): 3.5 px run over 18.5 px rise, ±5°, low confidence] |
  | ridge/slab in the figure | 18.5/13 px = 1.42 (nominal 300/225 = 1.33) | [read off Fig. 3(a)] |
  | cladding | air above, sapphire below | [read Fig. 3(a)] |
  | IDT of Fig. 2(a) and the modulators | Λ = 8 µm (one finger pair per period), 30 Al finger pairs, aperture 600 µm | [read p.2, p.4] |
  | finger width | not stated | Λ/4 = 2 µm (metallization 0.5) [guess] |
  | high-frequency IDTs (Fig. 4) | "2 µm-pitch", 15 finger pairs, 50 µm wide, on 200 nm LiNbO3 | [read p.4]; the pitch is the period Λ = 2 µm [derived: Fig. 2(c) puts SH leaving the cone at K/2π ≈ 0.5 µm⁻¹ ↔ 2.7 GHz, and the SH response is just above 2 GHz in Fig. 4(a)] |
  | interaction length L | the aperture, 600 µm (Fig. 1(a): the waveguide spanned by the fingers) | [read Fig. 1(a)]; App. A: "a 1 mW wave generated by a 100 µm-wide IDT…" |
  | IDT to waveguide | not stated (Fig. 1(b): the waveguide between two IDTs) | |
  | the g model's cell | several wavelengths wide, the ridge at the top centre; width, depth, side conditions not stated | [read off Fig. 3(a)] |

- **Electrical.** A two-terminal Al IDT, one port, GGB 40A probes and a ZNB20 VNA [read p.4]. "Series and parallel
  resonances correspond to short and open boundary conditions across the electrodes", at the X point [read p.2]. The
  driven model has the IDT, a reflector and PMLs [read p.3]. No microwave cavity.
- **Formulas.**
  - k²_eff, simulated: (π²/8)(Ωp²/Ωs² − 1), "to first order in (Ωp − Ωs)/Ωp" [read Eq. 1 p.2].
  - k²_eff, measured: π ∫ G(ω) dω / (4 C0 Ω0²), C0 fitted from −Im Y near DC, Ω0 the centre; a parabolic background
    removed for Fig. 2(a), a linear one for Fig. 4 [read Eq. 4 pp.4-5].
  - |t_bµ|² = (1 − |S11|²) |a_i|² / (2 G V²), |a_i|² the power in mode i [read Eq. 2 p.3].
  - g = −(ω/𝒫1) ∫ dA E1* δ_u ε · u0 E0, ω the optical frequency, 𝒫1 the time-averaged optical power (1 in a
    power-orthonormal basis) [read Eq. 3 = A4 p.6]; δ_u ε·u = δ_∂Ω (Δε Π_∥ − ε Δε⁻¹ Π_⊥ ε) u·n̂ − ε (p S/ε0) ε [read Eq.
    A1b]; the projectors' labels are ambiguous, the physics standard (Johnson MB and PE). The electro-optic effect of
    the wave's field is **not** included, only "shifts in the boundaries and the contribution of the photoelastic
    tensor" [read p.4].
  - "We normalize the displacement field u0 such that |b|² is the mechanical power density with units of W/m"
    (acoustic power per unit length of wavefront along the waveguide): g in (W·m)^-1/2 [read p.6]. The plotted g is
    |g| (App. B uses |Ap + b|).
  - h_oa/2 = g b L = g √(P_m L), P_m = |t_bµ|² P; measured h_oa/(2√P) = g |t_bµ| √L; also h_oa/2 = Δβ L/2 =
    k0 ∂_x n_eff L x (A6), ∂_x n_eff = c √(𝒢_B Ω_m² m_eff / (2ω0 Q_m)) (A7) [read Eqs. A5-A7 and 6].
  - Measured g: peak h_oa/(2√P) over the simulated |t_bµ| and √L; systematic uncertainty 27 % (Dahmani 2020:
    simulated t 8.9 % against measured 7.0 %) [read p.5].
- **Fig. 2(a)**: k²_eff (%) against θx, Λ = 8 µm, 225 nm slab, unit cell at X, simulated [read off: ±0.01 %-points]:

  | θx (°) | −90 | −80 | −70 | −60 | −50 | −40 | −35 | −30 | −25 | −20 | −10 | 0 | 5 | 8 | 10 | 20 | 25 | 30 | 40 | 50 | 60 | 70 | 80 | 90 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | Rayleigh | 0.045 | 0.067 | 0.154 | 0.29 | 0.43 | 0.544 | 0.579 | 0.587 | 0.558 | 0.49 | 0.35 | 0.22 | 0.148 | 0.112 | 0.091 | 0.012 | 0.004 | 0.035 | 0.10 | 0.124 | 0.114 | 0.083 | 0.052 | 0.045 |
  | SH | 0.005 | 0.006 | 0.025 | 0.043 | 0.024 | 0.004 | 0.028 | 0.113 | 0.254 | 0.42 | 0.802 | 1.01 | 1.046 | 1.054 | 1.043 | 0.859 | 0.702 | 0.520 | 0.19 | 0.021 | 0.004 | 0.012 | 0.013 | 0.005 |

  - Rayleigh: largest 0.587 % at ≈ −31°, zero near +24°, a second lobe of 0.125 % at ≈ 50°. SH: largest 1.055 % at
    ≈ +8°, a small lobe of 0.045 % at ≈ −57°. The text's "k²_eff only reaches 1.2%" for SH at Λ = 8 µm [read p.2]
    does not match the plotted 1.05 %.
  - Measured [read off: ±0.01]: Rayleigh −90: 0.115, −80: 0.140, −70: 0.207, −60: 0.32, −50: 0.435, −40: 0.506, −30:
    0.512, −20: 0.47, −10: 0.345, 0: 0.23 and 0.21 (two devices), 10: 0.131, 20: 0.101, 40: 0.12, 50: 0.161, 60:
    0.149, 70: 0.121, 80: 0.089, 90: 0.06. SH −40: 0.048, −30: 0.191, −20: 0.40, −10: 0.585, 0: 0.828 and 0.783, 10:
    0.846, 20: 0.636, 40: 0.155, 50: 0.01, 90: 0.02.
  - "SH response falls 20% below the simulated response at its peak near 0°"; "a reduction of around 10% in … d_YZY
    from 69 pC/N to 62 pC/N would lead to this reduction" [read p.4].
- **Fig. 4(b)**: summed k²_eff (%) against θx, Λ = 2 µm, 200 nm LiNbO3, integrated over 1-2.65 GHz, simulated [read off:
  ±0.15 %-points]:

  | θx (°) | −80 | −70 | −60 | −50 | −40 | −30 | −20 | −10 | 0 | 7 | 10 | 14 | 20 | 30 | 40 | 50 | 55 | 60 | 70 | 80 | 90 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | Rayleigh | 0.95 | 1.54 | 2.41 | 3.28 | 3.90 | 4.15 | 3.89 | 3.04 | 1.59 | 0.53 | 0.22 | 0.04 | 0.28 | 1.29 | 2.14 | 2.52 | 2.53 | 2.47 | 2.12 | 1.51 | ≈0.95 |
  | SH | 0.15 | 0.06 | 0.07 | 0.35 | 1.20 | 3.10 | 6.32 | 10.06 | 12.95 | 13.70 | 13.57 | 12.87 | 10.88 | 6.54 | 2.85 | 0.73 | 0.25 | 0.06 | ≈0.1 | 0.31 | ≈0.3 |

  - SH largest ≈13.7 % at ≈ +7°; Rayleigh ≈4.15 % at ≈ −30°.
  - Measured sum of both [read off markers: ±0.1]: −80: 3.08, −70: 1.02, −60: 1.58, −50: 2.28, −40: 7.67, −30: 7.08,
    −20: 10.09, −10: 11.78, 0: 12.40, 10: 11.46, 20: 9.60, 30: 7.37, 40: 4.10, 50: 2.22, 60: 2.07, 70: 0.30, 80: 0.03,
    90: 0.01.
  - For 2 µm-pitch IDTs 32 % of the energy is in the LiNbO3, 39 % in the sapphire, 29 % in the electrodes; the SH
    wave leaks 10 dB/mm at Λ = 8 µm [read p.2].
- **Fig. 3(b)**: g ((W·m)^-1/2) against θx, TE, Λ = 8 µm, the 1.25 µm ridge on the 225 nm slab, simulated with bulk p
  (solid) [read off: ±0.3; at −70, −30 and −10 interpolated past markers, ±0.5]:

  | θx (°) | −90 | −80 | −70 | −60 | −50 | −47 | −40 | −30 | −20 | −18 | −10 | −6 | 0 | 10 | 20 | 30 | 40 | 50 | 58 | 60 | 70 | 76 | 80 | 90 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | Rayleigh | 5.9 | 8.25 | 14.0 | 20.1 | 22.3 | 22.3 | 21.3 | 17.0 | 10.8 | 9.4 | 3.5 | 2.3 | 4.05 | 6.2 | 6.2 | 6.5 | 8.5 | 11.1 | 12.5 | 12.8 | 10.4 | 9.0 | 7.5 | 5.9 |
  | SH | 3.5 | 6.5 | 11.2 | 11.5 | 8.4 | 7.8 | 8.2 | 13.6 | 17.2 | 17.25 | 14.4 | 11.0 | 6.8 | 3.5 | 12.4 | 16.2 | 13.85 | 7.0 | 0.45 | 0.55 | 5.6 | 6.6 | 6.1 | 3.0 |

  - Rayleigh: peak 22.3 at ≈ −47°, minimum 2.3 at ≈ −6°, second peak 12.8 at ≈ 60°. SH: peaks 17.25 at −18° and 16.2
    at ≈ 31°, minima ≈1.2 at +6° and ≈0.4 at +58°, a local maximum 11.7 at −67°.
  - Best-fit (dashed) [read off: ±0.5]: Rayleigh peak ≈14.4 at −45°, second ≈8.4 at ≈57°; SH peaks ≈15.9 at −19° and
    ≈9.9 at ≈29°.
  - Measured (error bars ≈ ±27 %) [read off markers: ±0.1]:

    | θx (°) | −80 | −70 | −50 | −30 | −10 | 10 | 20 |
    | --- | --- | --- | --- | --- | --- | --- | --- |
    | Rayleigh | 0.72 | 7.39 | 13.14 | 10.47 | 2.79 | 7.51 | 5.12 |
    | SH | 3.30 | 12.50 | 6.85 | 16.07 | 13.49 | 3.46 | ≈5.85 |

- **Fig. 2(e, f)**, the IDT's response, Λ = 8 µm, θx not stated [read off]: G measured 3.95 mS at ≈673 MHz (Rayleigh)
  and 2.8 mS at ≈792 MHz with shoulders at ≈800 and ≈816 MHz (SH), on 0.6-1.7 mS of background; simulated 3.25 mS at
  ≈677 MHz, and 1.85 mS at ≈801 MHz with 1.2 mS at ≈816 MHz. |S11| measured −2.25 dB (673 MHz) and −1.35 dB (≈792
  MHz), simulated −1.9 dB (678 MHz) and −0.95 dB (801 MHz). The text: "near 700 and 800 MHz" [read p.2].
- **Fig. 2(c)**, slab bands at θx = 0 [read off]: at K/2π = 0.7 µm⁻¹ Rayleigh ≈3.45 GHz, SH ≈3.65 GHz, the sapphire's
  cone ≈4.0 GHz; SH leaves the cone at K/2π ≈ 0.5 µm⁻¹ (≈2.6-2.7 GHz; text 2.7 GHz). The axis says "Ω/2π (MHz)",
  its ticks 0-5 are GHz.
- **Fig. 5(b)**, g|t_bµ|√L (W^-1/2) against frequency, θx = −30° [read off log axis: ±5 %]: predicted Rayleigh 0.115 at
  ≈678 MHz, SH 0.039 at ≈800 MHz and 0.035 at ≈818 MHz; measured 0.088 at ≈677 MHz and ≈0.060 at ≈815 MHz (0.050 at
  ≈797 MHz). With g_sim(−30°, Rayleigh) ≈ 17 and L = 600 µm, |t_bµ| ≈ 0.28, |t_bµ|² ≈ 7.5 % [derived].
- **Missing or ambiguous.**
  - LiNbO3 and sapphire elastic, piezoelectric and dielectric tensors (only the photoelastic sources and d_YZY): k²
    goes as e²/(cε), 5-10 % between sets is 10-20 % in k². The angles of the peaks are robust.
  - Finger width and the electrodes' modelling (mass): the ratio Ωp/Ωs and k² by up to ±20 %. "X point of a finger-pair
    cell" is ambiguous: one pair per cell launches K = 2π/Λ, the Γ point of that cell and the X point of a one-finger
    (Λ/2) cell; the cell must give K = 2π/Λ.
  - The sapphire's depth and bottom condition: SH at Λ = 8 µm leaks (above the cone), so its eigenvalue depends on
    the truncation; Rayleigh is guided.
  - The ridge's walls and width definition: g by 5-10 %. The g cell's extent, depth and conditions; normalising
    |b|² needs the power flux through a y-normal plane per unit z, ill-defined for the leaky SH.
  - The optics: isotropic n = 2.15 for MB; LiNbO3 n_o, n_e and the sapphire's index for the mode not stated
    (sapphire ≈1.746 [guess]); λ ≈ 1551 nm.
  - EO left out: Shao 2019 found it as large as PE or larger, so the fitted thin-film p (32-70 % of bulk) may absorb a
    missing EO term; compare PE + MB only with the solid curves.
  - Typos: "Fig. 3(c)" and "Fig. 3(d)" in the text do not exist (Fig. 3(b) and Fig. 3(a)/2(d) meant); "1.2%" against
    1.05 % plotted.
- **First target**: the Rayleigh k²_eff at Λ = 8 µm, 0.587 % at θx ≈ −31° and the zero near +24°.

### Weaver et al., Nat. Nanotechnol. 19, 166 (2024), [doi 10.1038/s41565-023-01515-y](https://doi.org/10.1038/s41565-023-01515-y)

For `benchmarks.weaver2024`. Zotero UTWEW5DH: main text KLFI3DVX (journal pp. 166-172 = PDF pp. 1-7); SI U3E789XE (11
PDF pages; printed SI page = PDF page − 1, Table S1 on SI p.2). The Part 1 summary ("Piezoelectric and electro-optic
constants", Devices) holds Table S1 too. SEM scales: Fig. 1f-i are one JPEG strip (1702 × 413 px at 300 ppi) with
vector scale bars; at 600 dpi panel i is 4.17 nm/px (the 1 µm bar 240 px; the raster beneath ~8.3 nm/px, ±10 nm per
edge), panel h 31.8 nm/px (10 µm = 314 px). Check: the Si beam (530 nm) reads 0.517 µm and the waveguide holes
(320 × 187) 0.29-0.33 × 0.18-0.19 µm in panel i, so the SEM scale matches the design to ≈3 %.

- **Device** [read p.167, Fig. 1]: a suspended Si nanobeam OMC (optical ≈1550 nm, mechanics ≈5 GHz) with "a short
  phononic waveguide that is terminated by a piezoelectric block of lithium niobate"; the block sits on the Si beam,
  "electrically contacted on each side" by the two ends of a λ/2 MoRe nanowire resonator (ladder, flux-tunable),
  capacitively coupled to a 50 Ω feedline. The OMC's holes "are shaped such that the mechanical mode leaks out of the
  defect and couples to the lithium niobate block": "a single extended mechanical mode".
- **What they simulated.**
  - "We simulate the resulting electrical, mechanical and optical modes of the full device and sweep the length and
    width of the lithium niobate block to ensure mechanical hybridization" [read p.167]; predicted g_om,0/2π = 530
    kHz and g_em/2π up to 18 MHz [read p.167].
  - Mechanics: an eigenfrequency study of the whole transducer beam, the hybrid mode of block, waveguide
    and OMC [read SI p.2].
  - g_om: photoelastic and moving boundary, "following the method employed in reference [1]" (Chan 2012) [read SI
    p.2].
  - g_em: "evaluating the overlap energy between the electric field produced by the mechanical mode [...] and the
    electric field generated by the capacitor plates on the side of the lithium niobate block, as in reference [3] [Zou
    et al., PRA 94, 013812 (2016)], normalized by the zero point motion of the mechanical mode and the total energy
    stored in the microwave resonator" [read SI p.2].
  - The resonator: simulated frequency and external coupling matched to the measurement give the kinetic inductance,
    10 pH/□ [read SI p.2].
  - Fig. 1b-e are field plots (resonator current, displacement, optical |E|, the block's potential), no numbers [read
    p.168]. No number for the block alone.
- **Materials.**
  - LiNbO3 320 nm, X-cut; the device's long axis in plane at 30° from crystal Z "to maximize the electromechanical
    coupling rate" (citing Kuznetsova et al. 2001) [read p.167; SI Table S1]. The sense of the 30° (toward +Y or −Y)
    not given; the field across the block is then in plane at 120° (or 60°) from Z.
  - Si 220 nm, high-resistivity SOI; the beam's direction against Si ⟨100⟩/⟨110⟩ not given [read SI p.2]. Buried oxide
    3 µm, removed under the device and resonators (7 min BOE) [read SI p.2].
  - MoRe 45 nm, lift-off after the Si etch: pads, feedline, resonators and the contacts on the block's sides; 10 pH/□
    [read SI p.2, Table S1, §I-II].
  - No material constants given.
- **Table S1** [read SI p.2, all nm]: MoRe thickness 45; MoRe track width 130; LiNbO3 thickness 320; Si thickness 220;
  LiNbO3 block width 580; Si beam width 530; LiNbO3 block length 1200; waveguide lattice constant 490; defect lattice
  constant 372; waveguide hole major axis 320; minor axis 187; defect hole major axis 188; minor axis 181; coupler beam
  width 530; coupler-cavity separation 900; coupler hole spacing 490.
  - The main text has a "160-nm-wide superconducting molybdenum-rhenium (MoRe) nanowire" [read p.167], against Table
    S1's 130 nm track.
  - "Figure 1 of the main text shows a transducer with a narrower piezo width (506 nm)" [read SI p.2]; the SEMs are "a
    representative transducer from the same fabrication run" [read p.168]. So the measured device has Table S1's 580 nm
    block and the imaged one 506 nm (our reading; the wording is ambiguous).
  - "Our simulations show a 30-nm, or 6% tolerance in the lithium niobate piezo width" [read SI p.2]. The block's
    length trades g_em (shorter: less energy between the plates) against g_om (longer: less optical-mechanical
    overlap) [read SI p.2].
- **Read off the SEMs of the 506 nm device**, Fig. 1i at 4.17 nm/px:

  | Quantity | Value | Note |
  | --- | --- | --- |
  | block top face | 0.32-0.33 × 1.01 µm | orange overlay |
  | block with the MoRe on its walls | 0.475 µm wide | magenta strips on the sloped sides: 25 nm left, 80-100 nm right (colouring or tilt) |
  | sidewall | ≈75° from horizontal (74-77°) | [derived: (base − top)/2 ≈ 75-90 nm over 320 nm, and 95 nm per end over 320 nm from 1.2 to 1.01 µm]; the Fig. 1e wireframe (top ≈ 0.71 × base) gives ≈75° too [read off Fig. 1e] |
  | block against beam in the simulation | block wider: 112 against 102 px = 1.10, as 580/530 | [read off Fig. 1e] |
  | Si under the block | hidden; probably solid; 530 or 580 wide unknown | |
  | MoRe tracks on the Si (resonator side) | two strips along the beam's edges, 0.15-0.175 µm wide, ≈0.21 µm apart, the hole row between them; they climb the block's sloped walls; the block's top is bare | Table 130 nm, text 160 nm |
  | Si beam (block to OMC) | 0.517 µm | design 530 |
  | waveguide holes | 0.29 and 0.33 µm along the beam × 0.18-0.19 µm across; the major axis along the beam | design 320 × 187 |
  | first hole centre after the block | ≈0.21 µm from the block's end | |
  | waveguide pitch | 0.47 µm (one period) | design 490 |

- **Read off Fig. 1h** (31.8 nm/px; dips along the beam's centre line, ±0.03 µm per pitch): the block 0.99 µm long;
  from its OMC-side end ≈11-12 waveguide cells (pitch 0.48-0.51 µm), ≈3 transition cells, then the defect at pitch
  ≈0.38 µm (≈5 cells); the defect's centre ≈6.8 µm from the block (±0.2 µm); a similar mirror ≈6.8 µm on to the
  lower cross-shaped shield. On the resonator side the two MoRe tracks run ≈2.3 µm from the block to the trench edge
  and upper shield (±0.2 µm), then to the left and right ladder sections, so the resonator's two ends land on opposite
  sides of the block [read p.167]. Resonator footprint (Fig. 1f) ≈250 × 290 µm, a meander of ladder nanowire [read
  off: ±10 %]; wire length and ladder pitch not given; the device covers 0.15 mm² [read p.167].
- **Electrical.** The λ/2 resonator's two ends contact the block's side faces: the field in plane across the block's
  width; Fig. 1e shows the potential going 1 → 0 across it [read p.167-168]; differential and floating. Capacitively
  coupled to the 50 Ω feedline (transmission); three resonators on one line, the lowest without a block [read SI p.5,
  Fig. S2]. Flux tuning 1.8 GHz/A², ≈10 mT/A, up to 500 MHz; measured at ≈3 mT [read p.167; SI p.5]. No qubit.
- **Methods**: g_om the photoelastic and moving-boundary overlap (Chan 2012); no photoelastic constants given for Si
  or LiNbO3. g_em the overlap of the mode's piezoelectric field with the plates' field (Zou 2016), normalised to x_zpf
  and the resonator's total energy (the ħω/2 convention not stated); "up to" suggests a sweep over block length and
  width; the resonator's total capacitance or impedance not given. Measured g_em: the avoided crossing in the flux
  sweep (7.4 ± 0.9 MHz), 8.7 ± 0.6 MHz from time-domain fits [read p.167; p.169 Fig. 2f]; g_om by sideband asymmetry,
  pulsed [read SI p.4].
- **Simulated targets**: g_om,0/2π = 530 kHz [read p.167] (design goal "on the order of 2π × 500 kHz" [read SI p.2]);
  g_em/2π up to 18 MHz [read p.167] (goal g_em > 2π × 1 MHz [read SI p.2]); the 30 nm (6 %) width tolerance.
- **Measured** (SI Table S2, SI p.4, unless noted):
  - ω_m/2π = 5.043 GHz, κ_m/2π = 2.63 ± 0.12 MHz;
  - ω_o/2π = 193.087 THz (1552.6 nm [read p.167]), κ_o/2π = 4.99 ± 0.19 GHz, κ_oe = 3.65 ± 0.14 GHz, κ_oi = 1.34 ±
    0.07 GHz, η_o = 0.731;
  - resonator 5.07 GHz [read p.167]; κ_e/2π = 3.439 ± 0.144 MHz, κ_ee = 2.213 ± 0.097, κ_ei = 1.226 ± 0.106 MHz,
    η_e = 0.322;
  - **g_om,0/2π = 561 ± 51 kHz**; **g_em/2π = 7.4 ± 0.9 MHz** (8.7 ± 0.6 MHz in time domain [read p.169]);
  - C_em = 24.2 ± 4.4 (CW) [read p.167], 33 ± 10 (time domain) [read p.169];
  - a parasitic mode just below with g_em2/2π ≈ 17 MHz, κ_m2/2π ≈ 28 MHz; a second optomechanical mode at 5.072 GHz
    with g_em/2π = 1.76 ± 0.10 MHz, κ_m = 0.54 ± 0.01 MHz; six avoided crossings within 50 MHz, two optomechanically
    active [read SI p.7];
  - efficiency 0.9 % CW at 1 µW, pulsed (5.21 ± 0.03) × 10⁻⁵, N_add = 6.2 ± 1.8 [read p.168-170].
  - The g_em gap is put down to "the amount of parasitic capacitance in the microwave resonator, as well as the exact
    thickness of MoRe deposited on the sides of the lithium niobate block" [read p.167].
- **Missing or ambiguous.**
  - LiNbO3 constants (c, e, ε, ρ, p): g_em goes with e; Kovacs and Warner differ 5-20 % in the e that matter, ~2 % in
    frequency.
  - The sense of the 30°: 3m has no symmetry taking +30° to −30° in the X-cut plane; k² and the hybrid mode may differ
    by tens of %.
  - The measured block's width (580 or 506 nm: 6 % in frequency is the hybridisation); the ≈75° walls; the MoRe on
    the walls (45 nm nominal, thinner in practice; named by the authors); the track width (130, 160, or 150-175 nm
    read).
  - The Si under the block (solid? 530 or 580 nm?) and the Si direction (probably [110], Painter-type OMC [guess]).
  - Cell counts and transition (≈11-12 / 3 / ≈5 read off): the hybridisation depends strongly on the block-to-defect
    distance.
  - The resonator's total C and its parasitic capacitance (g_em ∝ 1/√C_total); the factor 2 of the zero-point energy;
    "up to 18 MHz" is a sweep's maximum, the nominal value may be lower.
  - A lumped estimate g_em ≈ (ω_m/2) √(k²_eff C_block / C_total), with C_total of a λ/2 ladder resonator at 5.07 GHz
    and L_k = 10 pH/□, puts C_total at tens of fF [derived, order of magnitude only]: a check, not a benchmark.
- **First target**: g_om ≈ 530 kHz of the whole beam (block, waveguide, transition, defect, mirror to the shield).

### Chiappina et al., Opt. Express 31, 22914 (2023), [doi 10.1364/OE.493532](https://doi.org/10.1364/OE.493532)

For `benchmarks.chiappina2023`. Zotero BZVT6RMD (PDF NLQGJUMW); p.N are PDF pages, p.1 = journal page 22914. Vector
plots digitised from the PDF's paths, raster ones by pixel analysis. A pure design paper: everything is simulated,
nothing measured.

- **Device.** LiNbO3 on SOI: a two-finger LiNbO3 "piezo box" on a suspended Si membrane, held by two phononic-shield
  chains that also carry the IDT's bus lines, joined end-on to a 1D Si OMC nanobeam whose inner section is a "phonon
  waveguide" [read p.2-3, Fig. 1b, 6d]. The microwave side is a transmon (or a high-impedance resonator) whose leads
  run onto the IDT [read p.4, Fig. 2a]. C_IDT from FE electrostatics [read p.5].
- **What they simulated**, separately:

  | # | Structure | Figure | Quantities |
  | --- | --- | --- | --- |
  | S1 | shield cell (Si block, Nb on top), 1D Bloch along the chain | Fig. 2c, d | bands, complete gap |
  | S2 | piezo box, 2 fingers, two shield chains of 5 periods a side, no OMC | Fig. 2b, e; 3a-d | modes, g_pe, isolation, energy decay, g_pe against N, modes against p |
  | S3 | OMC cells (mirror, waveguide), 1D Bloch, mechanics and optics | Fig. 4b, c | bands, breathing and optical gaps |
  | S4 | the cells along the defect, one Bloch solve per hole | Fig. 5c | breathing and Lamb gaps against hole index |
  | S5 | the OMC alone (27 holes) | Fig. 4a, 5a, b | modes 4.9-5.4 GHz with g_om; optical mode; Q_o |
  | S6 | the whole device, S2 and S5 joined | Fig. 6a-d | modes against p, g_om, g_pe, piezo participation, radiation loss |

- **Materials.**
  - Si 220 nm (membrane, box base, shield base, OMC) [read p.3]; orientation and constants not stated. Chan 2012 (ref.
    28, whose OMC this follows, p.6) has the beam along Si [100], (C11, C12, C44) = (166, 64, 80) GPa, and [110]
    moving bands < 10 % below 8 GHz; its p = (−0.094, 0.017, −0.051) (signs conventional) [read in Chan 2012].
  - LiNbO3 100 nm, "−z-cut LN" [read p.3]: crystal −z face up (c axis along −z of the device). In-plane orientation
    against the IDT not stated; "both g_pe and frequencies vary minimally with in-plane crystal rotations, with g_pe
    varying by <5% over a full 2π rotation" [read p.6]. Only "d15 = 69 pC/N [24]" printed, ref. 24 Weis & Gaylord,
    Appl. Phys. A 37, 191 (1985); why −z-cut: "so that the dominant LN piezoelectric coefficient, d15 = 69 pC/N,
    couples to modes with favorable symmetry properties" [read p.3]. Elastic, dielectric, density not printed.
  - Nb 80 nm, fingers, buses on the chains and the shields' top layer [read p.3]; constants not stated (isotropic
    E ~ 105 GPa, ν ~ 0.40, ρ = 8570 kg/m³ [guess]).
  - Buried oxide removed ("suspended silicon membrane", p.2). n of Si not given.
  - Loss numbers for the budget only: tan δ_LN = 1.7e-5; κ_q,LN/2π = 85 kHz at 5 GHz, κ_q,SOI/2π ~ 50 kHz [read p.5];
    Γ_LN/2π ~ 300 kHz, Γ_Si/2π ~ 4 kHz (TLS) [read p.9].
- **Coordinates** (Figs. 2c, 4b, 6d): x along the OMC beam and the IDT period, y in plane along the fingers and the
  chains, z up. In the shield cell's own drawing (Fig. 2c) the chain axis is called x.
- **Piezo box** (Fig. 2b top-view blow-up at 600 dpi, Fig. 3): p the IDT period, "used to parameterize the piezo box
  length, given by l_p = N p/2 where N is the number of IDT fingers" [read p.6]; the centre-to-centre distance of the
  two fingers is drawn as p/2, so p joins fingers of one polarity and the finger pitch is p/2. l_p, w_p the LiNbO3
  footprint along x and y; e the "silicon-piezo buffer parameter … which extends the silicon box length/width by an
  amount e compared to the piezo box" [read p.6], drawn on every side. N = 2 [read p.6].

  | Parameter | Value | Source |
  | --- | --- | --- |
  | (p, w_p, e) optimised | (795, 478, 102) nm | [read p.5, Fig. 3 caption] |
  | l_p = N p/2 | 795 nm | [derived: N = 2] |
  | Si box | 999 × 682 × 220 nm, (l_p + 2e) × (w_p + 2e) | [derived] |
  | LiNbO3 slab | 795 × 478 × 100 nm (bottom footprint) | [derived] |
  | whole-device design point | p = 820 nm (Fig. 6c, d): l_p = 820, Si box 1024 × 682 nm if w_p and e are unchanged | [read p.10, Fig. 6 caption; derived] |
  | finger width (x) | ~265-270 nm (2/3 of p/2, equal to b_y within reading), gap between fingers ~135 nm | [read off Fig. 2b: finger 125 px against p/2 = 185 px, ±15 nm] |
  | finger length (y) | the whole Si box's width w_p + 2e, on onto the tethers | [read off Fig. 2b] |
  | finger outer edges | ~60 nm inside the LiNbO3's ends (centres at ±p/4) | [read off Fig. 2b: ±20 nm] |
  | LiNbO3 walls | drawn sloped: the top face ~118 nm in on every side | [read off Fig. 2b frustum lines: ±20 nm; not in the text, perhaps cosmetic] |
  | electrodes | 80 nm Nb, conformal over the LiNbO3 (trapezoidal ridges) | [read p.3; read off Fig. 2b] |
  | e | "needed to protect against silicon/piezo box misalignment" | [read p.6] |
  | beam-to-box joint | the 529 nm OMC beam butts on the centre of the box's x face; last hole centre to the Si box's face ~440 nm (~1 a) | [read off Fig. 6d at 600 dpi: 52.4 px at 8.49 nm/px, ±30 nm] |

- **Shield chains** (Fig. 2c-e): a "block and tether" cell; a the period along the chain, b_x the block along it, b_y
  across it, t_y the tether's width, its length a − b_x; corners filleted (radius not given); Si 220 nm under a full
  metal layer drawn ~80/220 of the Si ("metal electrodes on top of a silicon base", p.3).

  | Parameter | Value | Source |
  | --- | --- | --- |
  | (a, b_x, b_y, t_y) | (445, 225, 265, 70) nm | [read p.4, Fig. 2 caption] |
  | tether length | 220 nm | [derived: a − b_x] |
  | layers | Si 220 nm, Nb 80 nm full cover | [read p.3; read off Fig. 2c] |
  | fillets | not given: ~20-35 nm on block corners and neck roots [read off Fig. 2c, rough]; `chiappina2023` takes 30 nm block corners, 50 nm tether roots [read off Fig. 2(c): ±15 nm] | |
  | periods | 5 on each side of the box on each chain (20 cells) | [read p.4 "5 shield periods"; counted in Fig. 2e, 6d] |
  | chain ends | a short tether stub at the outer end (clamped or absorbing presumably) | [read off Fig. 2e, 6d] |
  | layout | two parallel chains, one under each finger, ~p/2 apart; each finger runs on along its chain: left chain one terminal, right the other | [read off Fig. 2a, b, e, 6d] |
  | box to first block | short necks ~80-140 nm long (shorter than the 220 nm tether), ~t_y wide with flared roots | [read off Fig. 2b, 6d: ±40 nm; not stated] |
  | Fig. 6d check | block pitch 111 px, chain spacing 94.5 px, block ~76 px wide with its outline: a = 445 and p/2 = 410 within ~8 % | [read off Fig. 6d] |

- **OMC cells** (Fig. 4b): length a along x, width w, 220 nm, one elliptical through-hole, h_x its diameter along the
  beam and h_y across [read off Fig. 4a-c: ellipses, not rounded rectangles].

  | Cell | (a, w, h_x, h_y) | Source |
  | --- | --- | --- |
  | phonon mirror | (436, 529, 181, 334) nm | [read p.7, Fig. 4 caption] |
  | phonon waveguide | (436, 529, 295, 205) nm | [read p.7, Fig. 4 caption] |

- **OMC layout** (Fig. 4a = Fig. 6d, 27 holes): 8 mirror holes, 11 transition (defect) holes, 8 waveguide holes; the
  mirror end free (nothing attached in Fig. 6d), the beam ending ~1 a past the outer holes; the waveguide end on the
  piezo Si box [read off Fig. 4a at 1200 dpi, 6d at 600 dpi]. Fig. 5b shows 4 + 11 + 4 (a crop).
- **Defect taper** (not in the text): read off Fig. 4a at 1200 dpi, 2.384 nm/px from the mirror pitch. Spacings from
  hole centroids (±3 nm). Sizes less certain (a slightly perspective view of the model with black outlines; the raw
  scale gives the beam 553 nm against 529): calibrated per axis by a linear map fixed on the two end cells, from two
  pixel measures (white interior / white and outline); ±10 nm in h_x, ±8 nm in h_y in the defect [read off Fig. 4a;
  derived: linear end-cell calibration]. Index: hole 0 at the mirror end; "Fig. 5c" is the index of Fig. 5(c).

  | hole | Fig. 5c | x centre (nm) | spacing (nm) | h_x (white / outline) | h_y (white / outline) |
  | --- | --- | --- | --- | --- | --- |
  | 0 | | 0 | | 177 / 184 | 326 / 335 |
  | 1-6 | | 437 ... 2615 | 433-438 | 177-185 | 326-340 |
  | 7 | 1 | 3052 | 437 | 187 / 182 | 342 / 335 |
  | 8 | 2 | 3474 | 422 | 192 / 192 | 275 / 280 |
  | 9 | 3 | 3872 | 398 | 203 / 192 | 237 / 222 |
  | 10 | 4 | 4251 | 379 | 210 / 192 | 205 / 188 |
  | 11 | 5 | 4616 | 365 | 213 / 200 | 173 / 165 |
  | 12 | 6 | 4971 | 355 | 218 / 207 | 154 / 147 |
  | 13 (centre) | 7 | 5321 | 350 | 213 / 202 | 154 / 147 |
  | 14 | 8 | 5670 | 349 | 218 / 205 | 154 / 147 |
  | 15 | 9 | 6025 | 354 | 223 / 213 | 156 / 147 |
  | 16 | 10 | 6388 | 363 | 236 / 226 | 170 / 147 |
  | 17 | 11 | 6767 | 379 | 251 / 241 | 173 / 170 |
  | 18 | 12 | 7165 | 398 | 274 / 269 | 189 / 185 |
  | 19 | 13 | 7588 | 423 | 300 / 298 | 205 / 205 |
  | 20-26 | | 8024 ... 10641 | 436 | 288-300 | 205 |

  - Spacings symmetric about hole 13: 437, 422, 398, 379, 365, 355, 350 | 349, 354, 363, 379, 398, 423, 436 nm (least
    0.80 a); Fig. 6d gives the same profile within 5 nm [read off Fig. 6d].
  - The hole taper is asymmetric: on the mirror side h_y shrinks (334 → ~150) at nearly constant h_x (~181-215); on
    the waveguide side h_x grows (→ 295) and h_y (→ 205). The centre hole ~210 × 150 nm.
  - Ends: first hole centre to the mirror end 458 nm, last hole centre to the beam's end 436 nm [read off Fig. 4a]; ~445
    nm to the box's face in Fig. 6d.
  - The same topology as Mirhosseini 2020 ED Fig. 2d (27 holes, 8 + 11 + 8, centre at hole 14 one-based) and nearly
    the same centre hole (there d2 = 210 along, d1 = 157 across). Mirror and waveguide hole areas equal each other
    and Mirhosseini's ED Fig. 2d end cells: the products 181 × 334 = 295 × 205 = 205 × 295 = 320 × 189 = 60.5e3 nm²
    to 0.05 % (π/4 of it, the area, 47.5e3 nm²; "nearly constant area of the holes", Mirhosseini's Methods) [derived];
    the centre hole (product ~31e3 nm²) does not keep it.
  - Fig. 5c's index axis: x 1.17 to 12.08, ticks 2-12, band edges extremal at 7.0 and symmetric: 13 cells, cell 7 =
    hole 13 [read off Fig. 5c vector paths; derived].
- **Electrical.** Finger 1 with its chain's bus one terminal, finger 2 with the other the second; the qubit (C_q)
  across the two buses [read off Fig. 2a]. Which is driven or grounded, floating parts, air box, permittivities not
  stated. E_q is "the single-photon electric field generated by the transmon qubit across the IDT electrodes" [read
  p.4]. C_q = 70 fF (assumed transmon) [read p.4]; C_IDT "typically ~0.25 fF" [read p.5]; ζ_q = C_IDT/C_q ~ 4e-3
  [read p.5]. The electrodes' condition (shorted or open) in the mechanical eigensolve not stated. γ_rad was
  simulated, so the chain ends had an absorbing condition (PML or the like) in S2 and S6 [read p.9; derived]. No
  substrate.
- **Methods.**
  - Finite elements; Nelder-Mead optimisation of (p, w_p, e) and of the OMC "similar to that described in Ref. [28]"
    [read p.2, p.6, p.8].
  - g_pe, Eq. (1) [read p.4]: g_pe = ω_m / (4 √(2 U_m U_q)) ∫_LN D_m · E_q dV, over the LiNbO3 alone; D_m the
    "electric displacement field induced from mechanical motion in the piezo region"; E_q the field of V0 across the
    IDT; U_m the "total cavity mechanical energy"; U_q = ½ (C_q + C_IDT) V0², the "total IDT electrostatic energy"
    (C_q included): g_pe ∝ (C_q + C_IDT)^-1/2.
  - The √2 [derived]: first-order perturbation with U the peak (whole) energy of both modes gives
    g = ω/(4 √(U_m U_q)) ∫; Eq. (1)'s extra √2 is consistent only if U_m is cycle-averaged (half the whole) while U_q
    uses the peak V0. A code with peak energies for both differs by √2. Open too: D_m as e:S or the full D of a coupled
    mode, and under which electrode condition.
  - g_om = g_om,PE + g_om,MB, Eqs. (2), (3) [read p.7-8]: g_om,PE = (ω_o ε0 n⁴/2) ∫_Si E*·[p S]·E dV / ∫ D·E dV;
    g_om,MB = −(ω_o/2) ∮ (Q·n)(Δε |E_∥|² − Δ(ε⁻¹) |D_⊥|²) dS / ∫ D·E dV, Δε = ε_Si − ε_air,
    Δ(ε⁻¹) = ε_Si⁻¹ − ε_air⁻¹; Q "the normalized mechanical displacement field" (to the zero-point motion, implied).
  - Mode isolation: the distance to the nearest other mode; Fig. 3a shades the window between the nearest modes on
    both sides [read p.5 caption]. Piezo participation η_m: "mechanical energy participation in the piezo region"
    [read p.9]; LiNbO3 alone or with electrodes and Si box not stated. γ_rad: "acoustic radiation loss into the
    surrounding substrate … can be simulated" [read p.9] (presumably a complex eigenfrequency with PML). Q_o radiation-
    limited, kept above ~1e6 [read p.8].
  - Budget: η_om(τ) = Γ_om/(Γ_om + γ_m) (1 − exp(−(Γ_om + γ_m)τ)), Γ_om = 4 g_om² n_o / κ_o [read p.11, Eq. 4]; η_pe
    from a master-equation simulation [read p.10].
- **S1, the shield cell**: a complete gap "in excess of 1 GHz around 5.1 GHz" [read p.4]: 4.45-5.55 GHz, the band below
  topping at 4.44 GHz near k = 0.6, the one above flat at ~5.55 GHz [read off Fig. 2d: ±0.02 GHz]; a band 3.4-4.1 GHz,
  the lowest bands below 2.6 GHz [read off: ±0.05]. Energy density down > 4 orders over 5 periods for the 5.1 GHz mode
  [read p.4, Fig. 2e].
- **S2, the piezo box** ((p, w_p, e) = (795, 478, 102) nm, N = 2, C_q = 70 fF):
  - the mode of interest 5.114 GHz, g_pe/2π = 9.02 MHz (text "9.01 MHz") [read off Fig. 3a vector: ±0.001 GHz,
    ±0.02 MHz; read p.6]; isolation ">110 MHz" [read p.6], nearest modes 5.238 GHz (+123 MHz) and 4.850 GHz (−264 MHz)
    [read off Fig. 3a];
  - all modes of Fig. 3a (f GHz, g_pe/2π MHz) [read off, as above]: (4.820, 0.50), (4.850, 6.33), (5.114, 9.02),
    (5.238, 3.24), (5.259, 1.57), (5.312, 5.96), (5.378, 0.68);
  - the shape: the Lamb (z) part antisymmetric under the two fingers, a y "breathing" part in plane [read p.6, Fig.
    3c]; g_pe within 5 % over an in-plane turn of the LiNbO3 [read p.6]; C_IDT ~0.25 fF (typical, not for this
    geometry) [read p.5].
  - Fig. 3b, each N re-optimised (so N = 2 is not exactly Fig. 3a's design) [read off Fig. 3b vector: ±0.15 MHz]; "g_pe
    saturating beyond N = 4 fingers" [read p.5]:

    | N | 2 | 4 | 6 | 8 | 10 |
    | --- | --- | --- | --- | --- | --- |
    | g_pe/2π (MHz) | 9.3 | 18.0 | 13.6 | 15.1 | 15.1 |
    | isolation (MHz) | 146 | 65 | 41 | 31 | 29 |

  - Fig. 3d, modes against p at (presumably) fixed w_p = 478, e = 102 nm, N = 2: f (GHz) with g_pe/2π (MHz); the mode
    of interest in bold; M = two dots merged [read off Fig. 3d raster, parula bar 0-11 MHz: f ±0.002 GHz, g ±0.3 MHz]:

    | p (nm) | modes |
    | --- | --- |
    | 700 | 4.845 (6.0), 4.896 (0.3), **5.261 (11.0)**, 5.284 (0.7), 5.393 (0.3) |
    | 720 | 4.847 (6.0), 4.880 (0.1), **5.227 (10.3)**, 5.275 (2.6), 5.367 (0.3) |
    | 740 | 4.849 (6.0), 4.863 (0.5), **5.196 (9.8)**, 5.266 (3.2), 5.340 (0.5), 5.398 (6.0) |
    | 760 | 4.849 (5.8), **5.167 (9.3)**, 5.257 (3.4), 5.312 (0.7), 5.369 (5.8) |
    | 780 | 4.832 (0.5), 4.851 (6.0), **5.138 (8.9)**, 5.248 (3.2), 5.285 (0.8), 5.340 (5.7) |
    | 790 | 4.825 (0.7), 4.850 (6.0), **5.125 (8.6)**, 5.242 (3.2), 5.270 (1.0), 5.325 (5.7), 5.393 (0.7) |
    | 800 | 4.818 (0.5), 4.849 (6.0), **5.112 (8.4)**, 5.237 (2.9), 5.257 (1.7), 5.310 (5.5), 5.375 (0.7) |
    | 820 | 4.807 (0.5), 4.848 (5.8), **5.090 (7.7)**, 5.219 (1.7), 5.237 (2.9), 5.282 (5.2), 5.336 (1.0) |
    | 840 | 4.845 (5.7), **5.067 (7.2)**, 5.196 (0.7), 5.225 (3.2), 5.257 (4.8), 5.298 (1.4), 5.390 (1.2) |
    | 860 | 4.837 (5.5), **5.046 (6.7)**, 5.167 (0.3), 5.210 (2.6), 5.225 (4.6), 5.260 (1.9), 5.341 (1.7), 5.382 (0.1) |
    | 880 | 4.826 (5.2), **5.026 (6.2)**, 5.137 (0.1), 5.194 (4.5), 5.224 (2.6), 5.296 (2.4), 5.336 (0.1) |
    | 900 | 4.813 (5.0), **5.006 (5.8)**, 5.106 (0.1), 5.170 (2.4) M, 5.193 (3.4), 5.266 (2.9), 5.301 (0.3) |

    The mode of interest falls ~1.27 MHz per nm [derived: linear fit 700-900]; interpolated at p = 795: 5.119 GHz,
    8.5 MHz, 5 MHz and ~6 % off Fig. 3a (the colour bar's steps are ±0.2 MHz: a real difference, or another w_p, e).
- **S3, OMC cells**, Si alone, 220 nm [read off Fig. 4b, c raster at 600 dpi: edges ±0.03 GHz, ±1 THz]: mirror cell
  breathing-symmetric gap 3.25-5.46 GHz, optical gap 174.1-214.5 THz (dashed targets 5.1 GHz and 193 THz [read p.7
  caption]); waveguide cell breathing gap 3.40-4.32 GHz (5.1 GHz lies on a breathing band: "Breathing mode crosses 5.1
  GHz"), optical gap 179.0-237.2 THz [read p.7 caption; read off Fig. 4c]. Mirhosseini 2020's modified cell gives
  179.9-237.9 THz (ED Fig. 3c).
- **S4, the defect cells**: gap edges against index (GHz) [read off Fig. 5c at 600 dpi: ±0.02 GHz]:

  | index | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | breathing gap, low | 3.44 | 3.75 | 4.00 | 4.25 | 4.42 | 4.50 | 4.43 | 4.27 | 4.02 | 3.83 | 3.61 |
  | breathing gap, high | 5.38 | 5.28 | 5.17 | 5.09 | 5.04 | 5.02 | 5.01 | 4.95 | 4.86 | 4.74 | 4.58 |
  | Lamb gap, low | 4.43 | 4.88 | 5.29 | 5.66 | 5.87 | 5.95 | 5.88 | 5.74 | 5.48 | 5.13 | 4.79 |
  | Lamb gap, high | 5.70 | 6.07 | 6.41 | 6.69 | 6.86 | > 6.9 (off scale) | 6.85 | 6.66 | 6.37 | 6.02 | 5.66 |

  5.1 GHz lies in the Lamb gap at the waveguide end and above the breathing gap there [read p.9].
- **S5, the OMC alone**: (f GHz, g_om/2π kHz) (4.979, 133), (5.093, 314), (5.156, 854), (5.255, 290), (5.394, 129)
  [read off Fig. 5a vector: ±0.001 GHz, ±3 kHz]; text "854 kHz", "exceeding 850 kHz" [read p.8]. Optical target
  194 THz (1550 nm) [read p.6]; radiation-limited Q_o > 1e6 (κ_o,i/2π ~ 200 MHz) [read p.8].
- **S6, the whole device**, p = 820 nm, Fig. 6c's six modes [read off Fig. 6c vector: ±0.001 GHz, ±3 kHz, ±0.03 MHz,
  ±0.05 %]:

  | f (GHz) | g_om/2π (kHz) | g_pe/2π (MHz) | piezo participation (%) |
  | --- | --- | --- | --- |
  | 4.996 | 118 | 3.67 | 2.55 |
  | 5.094 | 316 | 2.78 | 1.85 |
  | **5.151** | **827** | **2.77** | **2.64** |
  | 5.192 | 343 | 5.27 | 10.6 |
  | 5.237 | 268 | 3.26 | 3.57 |
  | 5.325 | 136 | 2.35 | 6.04 |

  - The text for the red mode: g_om/2π = 826 kHz, g_pe/2π = 2.8 MHz, η_m = 2.3 % (2.64 % plotted); γ_rad/2π = 2.3
    kHz, 1-10 kHz for every Fig. 6 mode [read p.9]. Hybridisation window ">250 MHz"; "at least one mode … g_om/2π >
    650 kHz, g_pe/2π > 1 MHz, η_m < 5%" over it; η_m 1-10 % [read p.9].
  - Fig. 6a, b, modes against p (f GHz / g_om kHz from 6a's colour / g_pe MHz from 6b's) [read off raster: f ±0.002
    GHz, g_om ±15 kHz, g_pe ±0.15 MHz; the 820 nm column agrees with Fig. 6c within these]:

    | p (nm) | modes |
    | --- | --- |
    | 720 | 5.013/111/4.6, 5.107/449/3.2, 5.163/845/2.5, 5.251/307/1.9, 5.301/25/9.0 |
    | 740 | 5.008/111/4.3, 5.104/435/3.1, 5.160/845/2.4, 5.245/307/2.4, 5.279/12/8.6 |
    | 760 | 5.005/111/4.2, 5.101/393/2.8, 5.159/859/2.4, 5.239/322/3.8, 5.264/82/7.3 |
    | 780 | 5.001/111/4.1, 5.098/379/2.8, 5.156/859/2.2, 5.226/294/5.5, 5.248/195/5.2, 5.346/124/1.5 |
    | 800 | 4.998/124/3.9, 5.096/351/2.8, 5.154/859/2.5, 5.210/294/5.6, 5.243/252/3.9, 5.335/139/2.1 |
    | 820 | 4.995/124/3.8, 5.093/322/2.8, 5.150/830/2.8, 5.192/351/5.3, 5.237/280/3.4, 5.324/139/2.4 |
    | 840 | 4.992/124/3.6, 5.090/294/2.9, 5.146/775/3.5, 5.176/478/4.5, 5.229/280/3.2, 5.313/153/2.6 |
    | 860 | 4.989/124/3.5, 5.086/252/3.2, 5.136/604/4.2, 5.164/676/3.1, 5.222/265/3.2, 5.303/166/2.6 |
    | 880 | 4.987/124/3.2, 5.082/195/3.5, 5.124/435/4.2, 5.157/788/1.9, 5.212/238/3.2, 5.292/210/2.6 |
    | 900 | 4.984/124/3.1, 5.076/139/4.2, 5.111/337/3.6, 5.153/830/1.4, 5.201/210/3.2, 5.282/210/2.4 |
    | 920 | 4.980/124/2.8, 5.065/67/5.0, 5.096/280/2.5, 5.149/830/1.2, 5.185/195/2.9, 5.275/238/2.2 |
    | 940 | 4.977/124/2.6, 5.056/25/5.3, 5.090/252/1.9, 5.145/802/1.4, 5.175/238/2.8, 5.268/252/1.9 |

    The piezo-like mode (9.0 MHz at 5.301 GHz for p = 720) sweeps down through the OMC modes and anticrosses the 5.15
    GHz one near p = 850-870 nm (the dashed lines of Fig. 6a, b).
- **Budget** (not FE targets): Γ_om/2π = 153 kHz for g_om/2π = 826 kHz, n_o = 45, κ_o/2π = 800 MHz [read p.11; 4 ×
  826² × 45 / 800e3 kHz = 153.5 kHz, derived]; η_om = 37 % at τ = 500 ns, η_pe = 95 %, η_i ~ 35 %, η ~ 2 %, < 0.5
  added noise photons [read p.11-12].
- **Missing or ambiguous.**
  - LiNbO3 constant set (only d15; Weis & Gaylord named): ~10 % on g_pe. Its in-plane orientation (< 5 % by the
    paper). Si orientation and constants (up to several %; OMC bands sensitive). Nb constants and the Nb on the
    shield: 1-3 % on frequency, ±0.1 GHz on the shield's gap edges from the fillets.
  - Finger width, finger ends, sloped LiNbO3 walls (±15-20 nm, from a schematic): 2-5 % on f, 5-15 % on g_pe. The
    box-to-chain necks: isolation and frequencies (a few %). The chain ends: γ_rad only.
  - The electrodes' condition in the eigensolve (shorted or open): ~0.5-1 % on the piezo-like mode (large k², d15).
  - g_pe's normalisation (the √2; D_m as e:S or full D; over the LiNbO3 alone): up to 1.41, 10-30 % from D. C_IDT
    (~0.25 fF against 70 fF): negligible.
  - The OMC taper's hole sizes (±10 nm, read): ±30-60 MHz and ±10-20 % in g_om; the spacing profile is robust (±3
    nm). n_Si and p not stated (Chan 2012's). η_m's region; mesh and solver.
- **First targets**: the OMC cells (S3, fully specified but for the Si orientation) and the shield cell (S1: all but
  the fillets and Nb).

### Mirhosseini et al., Nature 588, 599 (2020), [doi 10.1038/s41586-020-3038-6](https://doi.org/10.1038/s41586-020-3038-6)

For `benchmarks.mirhosseini2020`. Zotero ERZJ7G6I (PDF YDNYNBMC); p.N are PDF pages (p.1 = journal page 599;
Methods pp. 6-8; Extended Data pp. 9-15: ED Fig. 1 p.9, 2 p.10, 3 p.11, 4 p.12). Fig. 1c from vector paths, ED
figures from their 600 dpi rasters. An experiment with a simulated design; the geometry is much less complete than
Chiappina 2023's (the same group's successor design).

- **Device.** AlN on SOI: a "wavelength-scale Lamb wave resonator – made from a slab of AlN on top of the silicon
  device layer – that is released from the underlying buried oxide layer and connected laterally to the peripheral
  substrate by patterned silicon tethers that act as acoustic mirrors", driven by "a pair of aluminium electrodes in
  the form of an interdigital transducer (IDT)" on the transmon's leads, joined through a phonon waveguide to a 1D Si
  OMC [read p.2].
- **What they simulated** [read p.6, ED Fig. 2]: S1 the piezoacoustic cavity alone (AlN slab with IDT on a Si
  beam, a 2D cross-shaped Si shield; ED Fig. 2a: ω_m, g_pe); S2 the OMC alone (27 holes; ED Fig. 2b: ω_m, ω_o,
  g_om); S3 the OMC's original (mirror) and modified (waveguide) cells, 1D Bloch, mechanics and optics (ED Fig. 3);
  S4 the whole transducer (Fig. 1b, c; ED Fig. 2c; ED Fig. 4: hybrid modes, g_om, g_pe against the IDT period
  900-950 nm). The in-plane dimensions "are scaled by a factor of 0.96 before device fabrication" (to match the
  measured optical resonances) [read p.6]: every simulated number here is of the unscaled geometry.
- **Materials.**
  - Si 220 nm, FZ, > 5 kΩ cm [read p.6]; orientation and constants not stated (Chan 2012, ref. 30: [100] along the
    beam, (166, 64, 80) GPa).
  - AlN 300 nm sputtered, c axis normal to the film, stress +55 MPa, (002) XRD FWHM 1.79° [read p.6]. Modified: "a
    charge constant that is a factor of 3 smaller than the typically observed bulk value (d33 bulk = 4.96 pm V⁻¹)"
    [read p.6], i.e. d33 = 1.65 pm/V [derived]; which entries are scaled (all of d or d33 alone; d or e) not stated;
    other AlN constants not stated.
  - Al electrodes ("evaporation of aluminium for IDT, qubit capacitor, resonator, CPW and device ground layer") [read
    p.9, ED Fig. 1 caption]; thickness not stated.
  - BOX 3 µm SiO2, removed by vapour HF; handle 750 µm Si, > 5 kΩ cm [read p.6, p.9].
  - The AlN box: a dry etch of a ~100 nm wide perimeter, the rest removed with hot H3PO4; "a local AlN piezoelectric
    box (typical dimension 2 µm × 0.5 µm) on the silicon device layer" [read p.6].
- **OMC cells** (ED Fig. 3a): a along the beam, b across (the beam's width), h thick; elliptical hole, d1 the diameter
  normal to the beam's axis, d2 parallel ("d1 (d2) designates the hole diameter normal (parallel) to the nanobeam's
  long axis", p.10). h, a, b = 220, 436, 529 nm, "identical for both cases" [read p.11, ED Fig. 3 caption].

  | | ED Fig. 3 caption | ED Fig. 2d end cells |
  | --- | --- | --- |
  | original (mirror) d1 × d2 | 366 × 205 nm | 295 × 205 nm |
  | modified (waveguide) d1 × d2 | 295 × 320 nm | 189 × 320 nm |

  **Conflict**: the two disagree in d1 of both cells; ED Fig. 3's drawing (original elongated across, modified along)
  fits both. The Methods say the modification keeps "the nearly constant area of the holes" [read p.6]: ED Fig. 2d
  gives (π/4) d1 d2 = 47.50e3 nm² for both, the caption 58.9e3 and 74.1e3 nm² [derived]; Chiappina 2023's 181 × 334
  and 295 × 205 cells share the 47.5e3 nm². The band edges settle it (VALIDATION.md, "Mirhosseini 2020"): ED Fig.
  3's original panel is neither, but Chan 2012's mirror cell 366 × 165 nm (47.4e3 nm², the same area) in isotropic
  Si (E 170 GPa, ν 0.28), and its modified panel ED Fig. 2d's 189 × 320 nm in Chan's anisotropic Si. The caption's
  d1 = 366 nm of the original cell is right, its d2 = 205 nm is not [derived].
- **OMC hole profile** (ED Fig. 2d) [read off at 600 dpi, 4.891 px/nm: ±0.5 nm]: 27 holes, "optical cavity region
  (shaded 13 central holes) … between a phonon/photon mirror (left seven holes) and a photon mirror/phonon waveguide
  section (right seven holes)" [read p.10 caption]; the shaded band spans index 8.1-20.8 [read off].

  | hole (1-based) | 1-8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20-27 |
  | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
  | d1, normal (nm) | 295.0 | 291.2 | 279.7 | 260.5 | 233.7 | 199.2 | 157.0 | 166.8 | 174.8 | 181.0 | 185.5 | 188.1 | 189.0 |
  | d2, parallel (nm) | 205.0 | 205.1 | 205.6 | 206.3 | 207.3 | 208.7 (±1, dot overlapped) | 210.0 | 243.6 | 271.1 | 292.5 | 307.8 | 316.9 | 320.0 |

  - The lattice constant per cell is not given anywhere; only a = 436 nm for the cells. Chiappina 2023's symmetric
    spacing taper to 0.80 a (its section) is a prior, a guess for this paper.
  - Beam width 529 nm and thickness 220 nm as the cells; the mirror end free in ED Fig. 2b, c [read off]. In the whole
    device the waveguide end joins one end of the AlN slab, the beam along the slab and the IDT's period [read off ED
    Fig. 2c, Fig. 1b].
- **Piezoacoustic cavity** (ED Fig. 2a, Fig. 1b): IDT period 930 nm (the design shown) and "beam width of 600 nm"
  under the AlN [read p.10, ED Fig. 2 caption]; the AlN box "typical dimension 2 µm × 0.5 µm" [read p.6]; ~8 (±1)
  raised finger blocks along the slab [read off ED Fig. 2a, c]; the shield a 2D array of cross-shaped Si blocks
  (220 nm, no metal in the rendering), ~3 rows each side of the slab, columns at the finger pitch [read off ED Fig. 2a,
  c, Fig. 1b: rows ±1]. Electrode thickness, finger width, AlN walls, shield cell and tethers not given. Fabricated
  periods swept by 20 nm around 885 nm (930 × 0.96 = 893 nm) [read p.7; derived]. "IDT period" is not drawn: as a
  same-polarity period (as Chiappina's), 8 fingers make a slab ~8 × 465 = 3.7 µm, against the "typical 2 µm × 0.5
  µm"; a 2 µm box holds ~4 fingers at 465 nm [derived]; unresolved. ED Fig. 4: "The period of the IDT has been varied
  along with the total length of the piezoacoustic cavity (that is, fixed total number of periods and exterior
  boundary region to AlN box)" [read p.12 caption].
- **Electrical.** A two-terminal IDT ("a pair of aluminium electrodes") across the transmon's capacitive leads [read
  p.2, Fig. 1d]; ground side, air box not stated (released: vacuum both sides). "Total qubit capacitance of C_q = 66.2
  fF, which includes the IDT contribution along with the junctions' capacitance, estimated at C_J = 4.6 fF"; E_c/h =
  292 MHz, E_J/h = 15.5 GHz, f_q = 5.7 GHz design [read p.6]. C_IDT alone not stated.
- **Methods.** g_pe "extracted by numerical calculation of the overlap integral between the electric field induced by
  the mechanical mode and the electric field from the qubit applied to the IDT with proper normalization to
  single-quantum level" [read p.6]: no formula; Chiappina 2023's Eq. 1 is the closest (with its √2 and D questions),
  with C_q = 66.2 fF in all (C_IDT inside). g_om: "numerical evaluation of surface and bulk contributions in a similar
  fashion to previous work [30]" (Chan 2012) [read p.6]. Measured g_om from the linewidth's broadening against pump
  photons (two-tone) for the 5.159 GHz mode, the others from Brownian peak areas referenced to it [read p.7].
  Γ_om = 4 n_c g_om² / κ_o [read p.3, p.15].
- **Simulated targets.**
  - S1, period 930 nm, beam 600 nm: ω_m/2π = 5.03 GHz, g_pe/2π = 5.8 MHz [read p.10, ED Fig. 2a].
  - S2: ω_m/2π = 5.16 GHz, ω_o/2π = 194 THz, g_om/2π = 1.09 MHz [read p.10, ED Fig. 2b].
  - S3 [read off ED Fig. 3b, c: ±0.03 GHz, ±1 THz]. Mechanics, one symmetry class plotted (colours = band order):
    original cell band 1 tops at 3.38 GHz (k ~ 0.75), band 2 bottoms at 6.22 GHz (k ~ 0.4): gap 3.38-6.22 GHz;
    modified cell band 2 runs 3.87 GHz (k ~ 0.28) to 5.98 GHz (k ~ 0.72), crossing the dashed line near k ~ 0.55; band
    1 tops at 3.29 GHz, band 3 bottoms at 5.98 GHz. The caption's dashed line is f_m = 5.3 GHz, but the lines sit at
    5.00 (top panel) and 4.72 GHz (bottom) on the printed axes [read p.11 caption; read off]. Optics, TE bands at X:
    original 176.2 and 209.4 THz (gap 176.2-209.4 THz), modified 179.9 and 237.9 THz (gap 179.9-237.9 THz); light line
    drawn; dashed at ~188 and ~200 THz, caption "f_o = 193 THz" [read off ED Fig. 3c; read p.11]. The modified gap is
    Chiappina 2023's waveguide cell's (179.0-237.2 THz) within 1 THz.
  - S4 at 930 nm (Fig. 1c = ED Fig. 2c = ED Fig. 4): ω_m/2π = 5.096 GHz, g_pe/2π = 2.58 MHz, ω_o/2π = 194 THz, g_om/2π
    = 668 kHz [read p.10, ED Fig. 2c]. Fig. 1c's four modes (f, g_om, g_pe): (5.032 GHz, 364 kHz, 3.22 MHz), (5.097,
    668, 2.58), (5.146, 577, 2.12), (5.226, 269, 1.59) [read off Fig. 1c vector: ±0.002 GHz, ±5 kHz, ±0.03 MHz].
  - ED Fig. 4, (f GHz, g_om/2π kHz, g_pe/2π MHz), bold the largest g_om [read off: ±0.002 GHz, ±5 kHz, ±0.03 MHz;
    each panel on its own ticks]:

    | IDT period (nm) | modes |
    | --- | --- |
    | 900 | (4.991, 270, 0.33), (5.074, 540, 1.46), **(5.126, 707, 1.71)**, (5.186, 347, 2.98), (5.263, 196, 3.18) |
    | 910 | (4.975, 238, 0.84), (5.062, 491, 2.05), **(5.119, 711, 2.22)**, (5.172, 417, 3.06), (5.247, 223, 2.70) |
    | 920 | (4.957, 208, 1.37), (5.048, 408, 2.74), **(5.110, 708, 2.53)**, (5.156, 500, 2.77), (5.234, 245, 2.13) |
    | 930 | (4.941, 165, 1.72), (5.031, 365, 3.23), **(5.096, 669, 2.58)**, (5.145, 578, 2.12), (5.224, 270, 1.59), (5.326, 145, 0.86) |
    | 940 | (5.012, 293, 3.52), (5.086, 621, 2.18), **(5.136, 642, 1.48)**, (5.216, 285, 1.19), (5.321, 152, 0.68) |
    | 950 | (4.990, 257, 3.35), (5.076, 571, 1.73), **(5.132, 683, 1.01)**, (5.210, 298, 0.91), (5.315, 158, 0.53) |

    "The 50 nm change of the period in ED Fig. 4 corresponds to approximately a 280 MHz change in the detuning
    between the OMC and piezoacoustic cavity modes" (−5.6 MHz/nm for the piezo mode); 20 nm ~110 MHz [read p.7].
- **Measured** (fabricated, ×0.96, period near 885 nm).
  - Mechanical modes (optical PSD) 5.1588, 5.2146, 5.2242, 5.2631 GHz with g_om/2π = 420, 500, 527, 692 kHz [read p.3,
    Fig. 2a caption]; transduction mode 5.159 GHz, g_om/2π = 420 kHz [read p.7].
  - Qubit-mechanics: least splitting 2g_pe/2π = 4.5 MHz (spectroscopy) [read p.3, Fig. 2b caption]; vacuum Rabi
    2g_pe/2π = 4.48 MHz, g_pe/2π = 2.24 MHz [read p.3, Fig. 3; derived]; T_swap = 104 ns, η_swap = 0.75 ± 0.03; modes
    at 5.159 and 5.23 GHz split resolved [read p.3].
  - T1,m = 357 ± 25 ns (γ/2π = 446 kHz); optomechanically measured γ_i,m/2π = 1 MHz [read p.3].
  - Optics: λ = 1541.7 nm, κ_i,o/2π = 0.80 GHz, κ_e,o/2π = 0.81 GHz [read p.3].
  - Qubit: T1 = 522 ± 9 ns, T2* = 678 ± 45 ns at 5.1 GHz; κ_e,q/2π = 120 kHz design (100 kHz in the Fig. 2 caption)
    [read p.3, p.6].
  - n_c = 44 at 2 µW, Γ_om/2π = 19 kHz [read p.7]; 4 × 44 × 420² kHz² / 1.61 GHz = 19.3 kHz [derived].
  - η_t = (0.88 ± 0.16)e-5, n_add = 0.57 ± 0.2, at 100 Hz repetition [read p.3].
- **Missing or ambiguous.**
  - The piezoacoustic cavity: finger count, finger width, electrode thickness, box length, shield cells, tethers.
    Only 930 nm, 600 nm, 300 nm AlN, the "typical" 2 × 0.5 µm and ~8 fingers from renderings: S1 (5.03 GHz, 5.8
    MHz) not better than ~5-10 % in f and ~30 % in g_pe. "IDT period" (a factor 2 in the finger pitch, decisive).
  - The AlN constants and which are divided by 3 (g_pe ∝ the factor); Al thickness (1-3 % in f); Si orientation.
  - The OMC lattice taper (±100 MHz, g_om by tens of %); the cells' d1 conflict (large on the bands); g_pe's
    normalisation (√2); ED Fig. 3's dashed line (none on the bands).
- **First target**: the OMC cells in both versions; the one that gives X-point optics 176.2/209.4 and 179.9/237.9 THz
  and the mechanical edges settles the conflict.

### Stockill et al., Nat. Commun. 13, 6583 (2022), [doi 10.1038/s41467-022-34338-x](https://doi.org/10.1038/s41467-022-34338-x), [arXiv 2107.04433v2](https://arxiv.org/abs/2107.04433v2)

For `benchmarks.stockill2022`. Read in the arXiv version 2107.04433v2 (Zotero 4HDU58N5, attachment YX8ZRVDD, 14 pages),
whose SI (sections A-G) follows the references; the main text's "see Methods" points there; the published Methods
were not read. p.N are arXiv PDF pages. Fig. 1c measured on the embedded raster (p.2: one 1668 × 1920 px image at 490
ppi, panel c at x 1410-1668): the 5 µm bar is 135 px (±1 px), **37.0 nm/px**; edges at half maximum between the
etched background (grey ≈ 30) and GaP (≈ 115); widths ±1 px (±37 nm). The false colours (yellow centre conductor, pink
ground) were drawn by hand: electrode edges only as good as the colouring.

- **Device.** A suspended 230 nm GaP film: a nanobeam OMC (optical ≈1555 nm, breathing mode 2π × 2.81 GHz)
  "mechanically connected to the piezoelectric resonator", a short GaP block whose breathing mode coplanar MoRe
  electrodes drive; block and beam held by acoustic shields. An on-chip MoRe spiral inductor and its stray
  capacitance form the matching LC; three OMC-and-block units on one inductor, one used at a time [read p.2, Fig. 1b,
  c]. No qubit.
- **What they simulated** (SI C, p.10):
  - the block alone, electrostatics: "stationary electrostatic study where we apply 1 V to the central electrode
    while the side electrodes are grounded": C_res = 0.17 fF [read p.10, Fig. S1];
  - the same, coupled piezoelectric frequency domain: "an AC-voltage oscillating at the drive frequency is applied to
    the center electrode", the admittance extracted; k²_eff = (f_p² − f_s²)/f_p² = 1.59 × 10⁻⁶ [read p.10, Fig. S1;
    main text p.2: "simulated piezoelectric coupling strength for the piezo-resonator alone"];
  - the geometry "consists of the piezoelectric resonator (center) with two tapered ends and two side pads" [read
    p.10, Fig. S1 caption]: no nanobeam, tether or shield;
  - mode shapes only (Fig. 1d): the OMC's and the block's breathing modes "around 2.8 GHz" and a cut of the potential,
    no numbers [read p.2];
  - the matching inductor's parasitic capacitance, "simulated limit of these devices at 12.6 fF" (method not given)
    [read p.12, SI F]. g0 is not simulated, only measured.
- **Materials.**
  - GaP 230 nm (block, pads, beam), zincblende (001) film; the device axis (beam and block) along [110], the block's
    width along [1̄10], thickness along [001] [read p.2, Fig. 1d axes; p.9, SI A].
  - e14 = −0.1 C/m² (printed "−0.1 C cm⁻²", a unit typo), citing Nelson & Turner 1968 [read p.9, SI A]. Elastic
    constants, ρ, ε not given (Part 1's Ioffe values [guess]).
  - MoRe 40 nm on the block and pads, sputtered, lift-off, no constants [read p.9, SI B; p.10, Fig. S1]. The spiral
    90 nm MoRe, 1 µm track and spacing [read p.2; p.12, SI F].
  - Sacrificial Al0.64Ga0.36P 1 µm, removed under the device (NH4F) [read p.9, SI B].
  - Substrate in the model: "1 µm underneath, a 1 µm-thick block of GaP is placed to account for the effect of the
    substrate" [read p.10, Fig. S1].
- **The piezoelectric tensor**, Eq. S1 [read p.9]: e′(φ) = (e14/2) [[0, 0, 0, 2a₂, −2b₂, 0], [0, 0, 0, 2b₂, 2a₂, 0],
  [−b₂, b₂, 0, 0, 0, 2a₂]], a₂ = sin 2φ, b₂ = cos 2φ, φ the angle from x to ⟨110⟩; at φ = 0, e′31 = −e14/2 and
  e′32 = +e14/2. "Non-zero values for e′31 and e′32, which couple an out-of-plane electric field to X and Y strain"
  [read p.9]: the normal field couples S1 and S2 with opposite signs; the width breathing (y′) goes through e′32.
  - Turning the zincblende tensor by 45° (x′ = [110], y′ = [1̄10]) gives e′31 = e14, e′32 = −e14, e′15 = e14,
    e′24 = −e14 [derived, numerically]: |e′31| = |e14|, not |e14|/2. If their model turned the crystal, S1 is only a
    display error; if S1 was typed in literally, their k² is 4 × smaller than a correct model's. The overall sign
    follows the sense of the 45° and does not enter k².
- **The block** [read off Fig. 1c at 37 nm/px unless tagged]:

  | Quantity | Value | Note |
  | --- | --- | --- |
  | thickness | 230 nm GaP, 40 nm MoRe on top | [read p.2, p.10] |
  | straight section, width (along [1̄10]) | 0.97-1.00 µm (26.1-27.2 px) | ±0.04 µm; overlay and GaP edge agree within 0.5 px |
  | straight section, length (along [110]) | 1.50 µm (y 140.5-180, ≈40 px) | ±0.05 µm; as the side pads' width |
  | top taper (shield side) | linear, 0.99 → 0.53 µm over 0.54 µm (14.5 px) | ±0.04 µm; flat end 0.53-0.55 µm |
  | tether, top taper to shield | 0.15 µm wide (GaP and MoRe lead), ≈1.0 µm long (y 97-126) | the lead on it ≈0.115 µm (3.1 px), on across the shield to a bond pad |
  | bottom taper (beam side) | linear, 0.99 → 0.60 µm over 0.54 µm (y 180-194.5) | ±0.04 µm; ends in the nanobeam (0.60-0.62 µm) |
  | block with tapers | ≈2.6 µm | [derived: 0.54 + 1.50 + 0.54] |
  | centre electrode | over the whole straight section, 0.97 × 1.5 µm; no set-back from the GaP edge visible (< 20 nm) | colouring only; the lead (0.115 µm) leaves from the top taper |
  | gap block to pad (etched through) | ≈50-65 nm a side | unresolved (1.5-2 px); the light deficit across it gives 1.37 px (51 nm) left, 1.76 px (65 nm) right [derived]; 40-100 nm plausible |

  The width check [derived]: the (001) plate wave along [1̄10] with σ_zz = 0 has the modulus c′11 − c13²/c33,
  c′11 = (c11 + c12)/2 + c44 = 171.5 GPa: 171.5 − 62²/140.5 = 144.2 GPa, v = 5.90 km/s (Ioffe's constants); for
  W = 0.98 µm f = v/2W = 3.01 GHz without the MoRe, which lowers it a few %. As f_p ≈ 3.0 GHz from Fig. S1 (below);
  the measured hybrid modes are 2.79-2.80 GHz. Block and OMC "are brought into resonance by careful design of the
  width" [read p.2].
- **Side pads** (ground electrodes): two GaP bridges, 230 nm, fully under 40 nm MoRe, across the beam (along [1̄10])
  on both sides of the block [read p.10, Fig. S1; read off Fig. 1c]; 1.52-1.55 µm wide (along the beam), as the
  straight section [read off]; suspended 2.74 µm on each side (74 px) from the gap to the trench edge, where they join
  the clamped membrane; the trench 6.6 µm wide (x 1437-1615) [read off Fig. 1c: ±0.05 µm]. The model's pads ≈2-3 µm a
  side [read off Fig. S1 render, perspective: ±30 %], probably to the trench edge; their mechanical condition there not
  stated.
- **The model's domain** (Fig. S1): the air is a **cylinder** with its axis along [110] (the beam) [read p.10, caption
  and render], radius ≈2.7-3.3 µm [read off: the disc spans about the pad chain (≈6.6 µm) and ≈2.7 µm in units of the
  1 µm substrate; ±20 %], length not readable (≈ the diameter). The substrate block 1 µm thick, 1 µm below [read
  p.10], ≈2.6-3 µm wide along [1̄10] [read off: ±30 %], smaller than the air: not a half-space. The potential at the
  air's edge is ≈0.2-0.3 V (scale 0-1 V) and the substrate sits at ≈0.25 V [read off Fig. S1]: the outer boundary is
  **not grounded**, probably zero charge.
- **The nanobeam** (not in the piezoelectric models) [read off Fig. 1c]: width 0.60-0.62 µm; 25 holes in one centred
  row, mirror pitch 0.54-0.55 µm (7 cells at each end) tapering to 0.44 µm at the centre, symmetric about hole 13 (the
  cavity's centre); holes ≈8 × 6-7 px, ≈0.30 × 0.24 µm (along × across), equivalent diameter 0.27-0.29 µm at the
  mirror and 0.23 µm at the centre (±0.04 µm); cavity centre to the block's straight-section end 7.65 µm (206 px),
  beam start to cavity centre 7.1 µm; taper end to lower shield ≈13.2 µm; the coupling waveguide 0.59-0.63 µm wide,
  ≈0.35 µm from the beam edge to edge, its photonic mirror 12 holes at 0.55 µm; the shields a square lattice of
  cross-shaped holes, a ≈ 0.56 µm (x) × 0.58 µm (y), crosses ≈0.5 µm across, 3 rows above the block, another shield at
  the beam's far end.
- **The matching circuit** (not simulated but the 12.6 fF): a square spiral, MoRe 90 nm, 1 µm track and spacing, 27
  turns, inner diameter 30 µm, air-bridge crossovers [read p.12, SI F]; the second device (Fig. S7) 26 turns, 31.5 µm
  [read p.13, SI G].
- **Electrical.** Model: centre electrode at 1 V, both pads grounded; for k² an AC voltage on the centre electrode,
  the admittance extracted [read p.10]; the outside not grounded [read off Fig. S1]. Experiment: a BVD with C_res
  parallel to R_m L_m C_m [read p.10, Fig. S2]; the match is the spiral L_match with its parasitic C_match to ground,
  straight onto the 50 Ω line (overcoupled) [read p.12]. Test inductors on bulk GaP at 4 K: C ≈ 19 fF, L ≈ 180 nH, Q =
  62, Z_match = √(L/C) = 3.1 kΩ, R_loss 2-4 Ω [read p.12]; it matches 192 kΩ to 50 Ω [read p.3; 3.1² kΩ² / 50 Ω = 192
  kΩ, derived]; the matching resonance at mK 2.85 GHz, 50-60 MHz above the mechanical modes [read p.3, p.5].
- **Methods.**
  - C_res: stationary electrostatics, 1 V centre, 0 V sides, the capacitance "extracted" (presumably Q/V or 2W/V²)
    [read p.10].
  - k²_eff: a frequency-domain sweep; f_s and f_p the maximum and minimum of |Y|; k² = (f_p² − f_s²)/f_p²; also the
    BVD k² = C_m/(C_m + C_res) (Eq. S3) [read p.10].
  - R_m = 2.1 MΩ for Q = 10⁵ by Eq. S2, R_m = (γ_m/ω²)(1/k² − 1)/C_res [read p.10]; (6.29 × 10⁵)/(2π · 2.8 GHz · 10⁵ ·
    0.17 fF) = 2.1 MΩ [derived].
  - g0: a fit of the power-dependent damping Γ = Γ0 + n_c g0² (L₊ − L₋) [read p.11, Eqs. S7-S8].
- **Simulated targets** (the block alone: tapers, pads, 40 nm MoRe, substrate block, air).
  - C_res = 0.17 fF [read p.2, p.10]; k²_eff = 1.59 × 10⁻⁶ [read p.2, p.10].
  - f_p − f_s ≈ 2.40 kHz [read off Fig. S1: dotted lines at 719.5 and 785 px, 27.3 px/kHz, ±0.07 kHz]; so f_p ≈ 3.0
    GHz (2.93-3.07) [derived: f_p = 2Δf/k²]. Fig. 1d's caption says "around 2.8 GHz": a 7 % tension, unresolved (2.8
    GHz needs Δf = 2.23 kHz; the dotted lines are 5 px further apart).
  - The admittance (Fig. S1, bottom) [read off: ±0.02 dB]: peak −54.16 dB at f_s, dip −56.55 dB at f_p, tails −55.15
    dB (at −12 kHz) and −55.5 dB (at +18 kHz). The axis is probably 10 log10(|Y|/1 S) [derived: 10 log10(2π · 2.8 GHz ·
    0.17 fF) = −55.2 dB, the curve's middle; 20 log10 gives −110 dB]. The features are ~1 dB deep, where a lossless
    BVD of these values would show a large peak and dip: the sweep had mechanical loss [derived]. A lossy BVD fits the
    whole curve (digitized at 600 dpi) to 0.002 dB rms with k² = 4.2 × 10⁻⁷ (4.16-4.33 × 10⁻⁷ for f_s 2.9-3.02 GHz),
    Q = 1.3 × 10⁶ and C0 = 0.154-0.165 fF; the tails alone (|f − f_s| > 5 kHz) give 4.3 × 10⁻⁷ [derived]. The 2.40 kHz
    between the extrema is the linewidth f/Q (2.3 kHz), not k² f/2 (0.63 kHz): **1.59 × 10⁻⁶ overstates their model's
    open/short k² 3.7 ×** [derived]; the benchmark's reference is 4.2 × 10⁻⁷.
  - C_match's simulated limit 12.6 fF (the spiral alone) [read p.12].
  - A 2D cut across [110] with ε_eff ≈ 2 gives C′ ≈ 0.09 fF/µm, C ≈ 0.14 fF over 1.5 µm [derived, conformal estimate];
    the gap from 50 to 300 nm changes that by ≈1.5 × [derived].
- **Measured** (the whole device: block, OMC, shields, spiral).

  | Quantity | Value | Source |
  | --- | --- | --- |
  | optical mode | λ_c = 1555.4 nm (ω_c = 2π × 192.743 THz); κ = 2π × 4.17 GHz, κ_e = 2π × 2.54 GHz; η_o = 0.61 | [read p.3; p.11, Fig. S3] |
  | mechanical (hybrid) modes | 2.790 and 2.799 GHz | [read p.3, Fig. 2b] |
  | g0 | 2π × 700 ± 8 kHz (2.799 GHz), 2π × 272 ± 14 kHz (2.790 GHz) | [read p.3; p.12] |
  | Γ_m | 2π × 67 ± 8 kHz (2.799), 2π × 191 ± 14 kHz (2.790) | [read p.3] |
  | C0 = 4g0²/(κΓ_m) | (7.0 ± 0.81) × 10⁻³ (2.799); (3.7 ± 0.5) × 10⁻⁴ (2.790) | [read p.3] |
  | lifetime | 61.4 µs (Q = 1.08 × 10⁶); dephasing-limited linewidth 2π × 67 kHz | [read p.5] |
  | relative g_em | g_em(2.790) ≈ 3 × g_em(2.799): the 2.790 GHz mode is "predominantly … in the piezo-resonator" | [read p.4] |
  | efficiencies | total 6.8 × 10⁻⁸; mechanics → optics 1.9 × 10⁻²; electrical → mechanics 3.6 × 10⁻⁶ (3.4 × 10⁻⁶ on the second device) | [read p.4; p.14] |
  | noise | n_th = 0.55 ± 0.05 at 40 fJ; p_sw = 3.2 % | [read p.4] |
  | matching resonator | 2.85 GHz at mK; red-shifts with T (kinetic inductance) | [read p.3; p.12-13] |
  | second device | transduction peak at 2.807 GHz | [read p.13] |

- **Missing or ambiguous.**
  - GaP c, ρ, ε (ε ±5 % gives C_res ±2 %; f ∝ √(c/ρ)). MoRe's E, ν, ρ, composition (e.g. Mo60Re40, ρ ≈ 13.5 g/cm³,
    E ≈ 350-400 GPa [guess]): 40 nm adds ≈55 % areal mass and ≈45 % areal stiffness to 230 nm GaP, a few % in f.
  - The gap (40-100 nm): C_res is logarithmic in it. Pad length and end condition (2.74 µm; fixed at the trench?):
    weak unless pad modes come near 3 GHz. The tapers' ends in the model (free, or cut at the tether and beam?).
  - The air cylinder (R ≈ 3 µm, outside zero charge inferred: a grounded one adds a few % of C_res); the substrate
    block's width (≈3 µm, small); electrode set-back and walls (none seen, vertical assumed).
  - The e tensor in their model (S1 halves e′31: 4 × in k² if literal); the loss or step of the admittance sweep (k²
    from extrema inflated if Q k² < 1); the block's width (0.97-1.00 µm read; f_p ≈ 3.0 GHz derived against "≈2.8 GHz";
    7 % in f is ±70 nm in W).
- **First target**: C_res = 0.17 fF (electrostatics alone).

### Bochmann et al., Nat. Phys. 9, 712 (2013), [doi 10.1038/nphys2748](https://doi.org/10.1038/nphys2748)

For `benchmarks.bochmann2013`. Zotero QCFBKKZQ: main text J34VTV4D (journal pp. 712-716 = PDF pp. 1-5); SI 84MWFJTG
(13 pages, printed numbers). No Methods or fabrication section: no AlN deposition, c-axis or substrate details. The
Part 1 note ("Devices") says the paper has no simulation; it does claim simulations agreed, without giving any number.

- **Device.** One suspended AlN beam, 0.33 × 1 × 100 µm³, "patterned as an optomechanical crystal", a localised
  breathing mode ≈4.2 GHz and an optical mode ≈196 THz. "The beam also includes a pair of aluminium electrodes
  connected to an on-chip, broadband microwave transmission line". Light through an evanescently coupled AlN rib
  waveguide with grating couplers [read p.712; Fig. 1a, c].
- **Simulations mentioned, no numbers**: the optical field and breathing displacement (Fig. 1b) [read p.713]; a driven
  simulation of the whole beam, "Colour coding of the suspended beam indicates mechanical displacement of the
  electrically driven device (numerical simulation)" [read p.713, Fig. 1c caption]; the extensional modes,
  "Identification and numerical simulation of mechanical modes", the beam between two block anchors with labels 41,
  130, 170 MHz and 4.24 GHz [read p.713, Fig. 2d]; g_om/2π = 30 ± 5 kHz "in agreement with numerical simulations
  (Supplementary Information)" [read p.712], though the SI has no simulation, only measurement theory; "we measure
  dω_cav/dV_dc = 2π × 310 MHz V⁻¹, in agreement with numerical simulations" [read p.714]: no simulated value, method
  or geometry.
- **Materials.** AlN beam 330 nm thick, 1 µm wide, 100 µm long [read p.712]; orientation not stated (sputtered,
  c axis normal [guess]); "a pair" of Al electrodes on the beam, thickness and layout not stated [read p.712]; on-chip
  lines Al 100 nm thick, 10 µm wide, 300 Ω/cm at room temperature [read SI p.2]; rib waveguide AlN 950 nm wide, 330 nm
  high, a 230 nm partial etch, 700 nm gap to the OMC [read SI p.1]; substrate and release not stated; no constants
  (Tsubouchi & Mikoshiba, Part 1 [guess]).
- **Geometry.**

  | Quantity | Value | Source |
  | --- | --- | --- |
  | beam | 0.33 × 1 × 100 µm | [read p.712] |
  | beam width, check | 1.07 µm | [read off Fig. 1b: the 2 µm bar 131 px at 600 dpi, 65.5 px/µm; edges ±0.05 µm] |
  | OMC holes | one centred row; pitch ≈0.52-0.55 µm at the field's ends, ≈0.44-0.46 µm at the centre (smallest near the defect); 25 holes in the 11.6 µm field | [read off Fig. 1b: ±0.02 µm per pitch] |
  | hole size | ≈0.15-0.25 µm (too blurred); the mode plot shows slots elongated across the beam near the centre | [read off Fig. 1b; shape uncertain] |
  | electrode section | from one anchor over ≈50 % of the length (≈52 µm); the OMC in the other half | [read off Fig. 1a, angled SEM: ±5 µm] |
  | OMC centre | ≈80 µm from the electrode-side anchor (≈20 µm from the other) | [read off Fig. 1a, where the rib's arc is closest: ±5 µm] |
  | electrode cross-section | not given; Fig. 1c shows a wide yellow strip on top and a thin layer at the beam's lower edge: a top and bottom pair (sandwich), not conclusive | [read off Fig. 1c] |
  | electrode capacitance | C = 12 fF ("mechanically active beam electrodes form a capacitor") | [read SI p.2] |
  | anchors | blocks in Fig. 2d; really the AlN film's edges | [read off Fig. 2d] |

  The capacitance [derived]: a parallel-plate sandwich over the full 1 µm with ε33 = 9.5 × 10⁻¹¹ F/m and t = 330 nm
  gives 12 fF over 42 µm (11.5 fF at 40 µm, 14.4 fF at 50 µm), as the ≈50 µm read off Fig. 1a; two coplanar strips on
  top of the 1 µm beam give only ~2-4 fF over 50 µm. So 12 fF points to top and bottom electrodes over ≈40-50 µm, the
  field along the film's normal.
- **Electrical.** RF or DC across the electrode pair through wire bonds and the Al lines; RC cut-off ≈10 GHz; the
  quoted voltages "refer to the actual voltage across the suspended beam electrodes" [read SI p.2]. No matching
  circuit; room temperature. g_em/2π up to 40 MHz extrapolated "when coupled to a single superconducting qubit"
  (after O'Connell 2010) [read p.715; SI p.12].
- **Methods.** dω_cav/dV_dc: the cavity dip in probe transmission at V_dc = −5, 0, +5 V; "The shift is linear and
  preserves the sign of the applied voltage, in contrast to capacitive actuation" [read p.714, Fig. 2c].
  dω_cav/dV_rms on mechanical resonance from S21 at 4.24 GHz [read p.714]. g_om from the thermal PSD calibrated by an
  optical phase-modulation reference (Gorodetsky) [read SI p.4-6]. Extensional modes from the thermal PSD and driven
  S21 at 20-200 MHz, identified by FE [read p.713-714].
- **Targets** (all measured):

  | Quantity | Value | Source |
  | --- | --- | --- |
  | static tuning | dω_cav/dV_dc = 2π × 310 MHz/V, linear; +5 V moves the dip ≈ +1.55 GHz, −5 V ≈ −1.55 GHz (DC on the electrode half, the cavity in the other) | [read p.714; read off Fig. 2c: dips at −1.5, 0, +1.5 GHz] |
  | dynamic tuning at 4.24 GHz | 2π × 300 MHz/V_rms | [read p.714] |
  | optical mode | 1531.5 nm (196 THz); Q_i = 130,000; κ/2π = 2.5 GHz; T = 37 % on resonance | [read p.712-713] |
  | breathing mode | ω_m/2π = 4.24 GHz; Q = 2500; Γ_m/2π = 1.7 MHz | [read p.712] |
  | g_om/2π | 30 ± 5 kHz | [read p.712] |
  | extensional modes (driven S21) | ≈41.7, 126, 172 MHz; Fig. 2d labels 41, 130, 170 MHz (split into multiplets by the electrodes) | [read off Fig. 2a: ±1 MHz; read p.713, Fig. 2d] |
  | electrode C | 12 fF | [read SI p.2] |

  - The tuning's size [derived, rough]: Tsubouchi's d31 = −2.65 pm/V; 1 V across 330 nm gives a free axial strain of
    8.0 × 10⁻⁶ under the electrodes; with both ends clamped and electrodes over f ≈ 0.4-0.5 of the length, the rest
    (and the OMC) takes ≈ −f × 8 × 10⁻⁶ = 3.2-4.0 × 10⁻⁶ of opposite sign; with |Δω/ω| ≈ (0.5-1) × strain, 0.3-0.8
    GHz/V. The measured 0.31 GHz/V is in range: a sandwich and clamp-transmitted axial strain.
  - The bare 100 µm AlN bar's first extensional mode is 46.6 MHz (E = 1/s11 = 283 GPa); holes and Al bring it toward
    41.7 MHz [derived].
- **Missing or ambiguous.** The electrode layout (sandwich or coplanar; decisive: coplanar gives a mostly lateral field
  and far less d31 strain), Al thickness, whether a bottom electrode exists; the electrode's length and place (tuning
  ∝ the actuated fraction); AlN's c axis and polarity (the tuning's sign only); the OMC's design (Painter-like, read
  pitch 0.44-0.55 µm; ∂ω_opt/∂ε needs a 3D optical model, ±50 %); AlN photoelastic constants (not in Part 1;
  scarce); anchors, undercut, substrate (rigid ends are central to the static tuning); residual stress (not to first
  order); which simulation "agreed". Agreement within a factor ~2 at best.
- **First target**: the extensional modes 41.7, 126, 172 MHz (they fix the electrode's extent); then the tuning.

### Han, Zou & Tang, PRL 117, 123603 (2016), [doi 10.1103/PhysRevLett.117.123603](https://doi.org/10.1103/PhysRevLett.117.123603)

For `benchmarks.hbar` (`run_han`). Zotero B6KY6Q4P: main text (pp. 123603-1...6, p.N) and supplement (4 pages, S p.N).

- **Device.** A high-overtone bulk acoustic resonator: thin c-axis AlN on thick oxidised high-resistivity Si, a
  phononic Fabry-Pérot of longitudinal thickness modes near 10 GHz, FSR ≈ 9.1 MHz, mode number n0 ≈ 1100 [read
  pp.2-3]. A planar superconducting LC ("Ouroboros", NbTiN on sapphire) is flipped and held a few µm above the AlN;
  the coupling is contact-free, through the fringing E_z of its capacitor pads [read p.3, Fig. 1(b, c)].
- **What they simulated**: HFSS of the Ouroboros to put ω_a/2π ≈ 10 GHz "in presence of the dielectric loading of the
  BAR" and for E_z (Fig. 1(e)); no other number [read p.3]. Semi-analytic estimates of g_n (supplement): a general
  overlap, a 3D parallel-plate limit (1.9 MHz), an ideal limit (50 MHz), an inferred lateral overlap η ≳ 0.8 [read S
  pp.1-3]. Fits: the multimode S11 (Eq. 3) and the time domain (S Eqs. 13-17). No FE piezoelectric model.
- **Materials and geometry.**

  | Layer | Value | Source |
  | --- | --- | --- |
  | AlN | d = 550 nm, c axis normal, deposited | [read p.2, Fig. 1 caption; p.3] |
  | SiO2 (thermal, on the Si) | thickness not stated | [read p.2] |
  | Si substrate | t = 500 µm; orientation not stated | [read p.2] |
  | vacuum gap Ouroboros-AlN | d0 ∼ 10 µm (S p.3); "a tiny gap of a few microns" (main) | [read p.3; S p.3] |
  | sapphire chip of the LC | d1 = 127 µm; cut not stated | [read p.3; S p.3] |
  | NbTiN | 50 nm, Tc ≈ 13 K | [read p.3] |
  | spacers | at the four corners of the BAR chip | [read p.3] |
  | capacitor's central round pad | R_C = 40 µm (axis to the pad's edge) | [read Fig. 1 caption; Fig. 1(c)] |
  | w | 10 µm: the **gap** between the central pad and the open ring | [read caption; read off Fig. 1(c): arrows across the gap] |
  | s | 30 µm: the **width of the open-ring pad** | [read caption; read off Fig. 1(c)] |
  | inductor | a long arc of wire 25 µm wide, mean radius 593 µm | [read Fig. 1 caption]; ring ≈1.2 mm across [read off Fig. 1(d), 200 µm bar: ±10 %] |
  | not stated | the ring's opening angle, feed, BAR chip size | |
  | lateral mode extent | held under the pads by the δv/v (electrical loading) effect, "to be published" (ref. 41) [read p.3]; η ≳ 0.8 inferred [read S p.3] | |

  - Constants not stated; the formulas use e33, ε_r,AlN and ρ. e33 = 1.55 C/m², ε_r,AlN = 9 and ρ = ρ_Si = 2329 kg/m³
    reproduce 1.9 MHz (1.85) and 50 MHz (48.8); ρ_AlN = 3255 gives 1.56 and 41 MHz [derived]. The supplement
    "neglected the difference of mechanical properties of AlN from those of Si": ρ is probably ρ_Si.
  - v_AlN/2d ≈ 10 GHz [read S p.2]: v_AlN ≈ 11 km/s [derived]. v_Si = 9.2 km/s longitudinal (FSR ≈ v_Si/2t ≈ 9.2 MHz)
    [read p.2]; the measured 9.12 MHz [read p.4] gives v = 9.12 km/s for 500 µm [derived]. ε_r,Si enters the 3D-LC
    formula, value not given (11.7 [guess]); ε_r of sapphire likewise.
- **Electrical.** The LC's capacitor field E_z passes through the AlN, driving thickness modes by e33 E_z, i.e. S_zz
  [read p.2]. Read out inductively with an off-chip loop in reflection [read p.3]. ω_a/2π = 10.1740 GHz at 1.7 K
  (fit); κ_a,i/2π = 0.27 MHz, κ_a,e/2π = 0.12 MHz [read p.4]. Copper box, closed-cycle refrigerator, base 1.62 K,
  probe power < −60 dBm [read p.3].
- **g** [read Eq. 2 p.2; S Eqs. 1-7]:
  - H/ħ = ω_a a†a + Σ ω_bn b_n†b_n + Σ g_n (a†b_n + a b_n†) [read Eq. 1 p.2]; H_piezo = e33 ∫ E_z S_zz dV [read S Eq. 1].
  - g_n = (e33 / (2√(ε0 ρ))) √(ω_a/ω_bn) ∫_Vpiezo ζ_z ∂ξ_nz/∂z dV, ζ normalised by ∫ ε_r |ζ|² dV = 1 over all space,
    ξ_n by ∫ |ξ_n|² dV = 1; from E = √(ħω_a/2ε0) ζ (a + a†) and u_n = √(ħ/(2ρω_bn)) ξ_n (b_n + b_n†), S_zz-E_z alone.
  - Thickness modes [read S Eqs. 8-12]: ξ_nz = √(2/(A_m t)) cos(ω_bn z/v), uniform over A_m, AlN and Si mechanics
    alike; ζ_z0 ≈ 1/√(ε_r,AlN A_e t_e), A_e and t_e the microwave mode's effective area and depth;
    g_n ≈ [e33/√(2ε0 ε_r,AlN ρ)] [A_ovlp/√(A_m A_e t t_e)] [1 − cos(nπd/t)] (S Eq. 11); near the optimum
    g_n0 ≈ e33 √2 / √(ε0 ε_r,AlN ρ) · 1/√(t t_e) · η, η = A_ovlp/√(A_m A_e) (S Eq. 12). Best when d is an odd number of
    acoustic half-wavelengths; [1 − cos(nπd/t)] has period Δn = 2n0, 20 GHz: a very broad coupling band.
  - The 3D-LC limit (the BAR between plates): η = 1, t_e = d + (ε_r,AlN/ε_r,Si) t: g_n0,3D ≈ 2π × 1.9 MHz [read S p.2].
  - The ideal limit (field in the AlN alone, t_e = d, η = 1): g_n0,max ≈ 2π × 50 MHz [read S p.2].
  - The Ouroboros: t_e > d + ε_r,AlN d0 + (ε_r,AlN/ε_r,sapphire) d1 ≈ 184 µm; with the measured 2.4 MHz, η ≳ 0.8 [read
    S p.3]; 2.4/50 · √(184/0.55) = 0.88 [derived]; 184 µm needs ε_r,AlN ≈ 8.5-9 with ε_r,sapphire ≈ 11.6 (c axis), or
    8.5 with 10 [derived].
  - The fit [read Eq. 3 p.4]: S11(ω) = −1 + 2κ_a,e / [−i(ω − ω_a) + κ_a,i + κ_a,e − Σ_n |g_n|²/(i(ω − ω_bn) − κ_bn)].
    The κ are amplitude rates (half widths, Q = ω/(2κ)), confirmed by the time-domain fit A e^(−κt) e^(−iωt) (S Eq.
    13) and by C = g²/(κ_a κ_b): 2.4²/(0.39 · 0.10) = 148 as printed; C = 2178 for Q = 7.5 × 10⁵ needs κ_b = ω_b/(2Q) =
    2π · 6.8 kHz, 2.4²/(0.39 · 0.0068) = 2170 [derived].
- **Targets.**

  | Quantity | Value | Source |
  | --- | --- | --- |
  | FSR, calculated | v_Si/2t ≈ 9.2 MHz | [read p.2] |
  | FSR, measured | 9.12 MHz | [read p.4] |
  | microwave mode (uncoupled) | f_a = 10.1740 GHz | [read p.4, fit at 1.7 K] |
  | thickness mode (uncoupled) | f_bn0 = 10.1733 GHz, n0 ≈ 1100 | [read p.3-4] |
  | hybrid modes | 10.171 and 10.176 GHz (spectrum); 10.1712 and 10.1760 GHz (time domain) | [read p.3; S p.3] |
  | g_n0/2π, measured | 2.4 MHz at 1.7 K; Fig. 3(c): 2.38 MHz (1.7 K) rising to 2.54 MHz (7.2 K), each point another thickness mode | [read p.4; read off Fig. 3(c): ±0.02 MHz] |
  | Q in Fig. 3(c) | Q_a,i ≈ 1.8 × 10⁴ (1.7 K) falling to ≈2.4 × 10³ (7.2 K); Q_bn 4.9 × 10⁴ at 1.7 K, scattered 1.1-5 × 10⁴ | [read off Fig. 3(c): ±10 %]; Q_a,i = 10.17 GHz/(2 · 0.27 MHz) = 1.9 × 10⁴ and Q_bn0 = 10.17/(2 · 0.10) = 5.1 × 10⁴ [derived] |
  | κ_a,i/2π, κ_a,e/2π, sum | 0.27, 0.12, 0.39 MHz | [read p.4] |
  | κ_bn0/2π | 0.10 MHz | [read p.4] |
  | C (that mode) | 148 | [read p.4] |
  | best mechanical Q_i | 7.5 × 10⁵; f·Q = 7.5 × 10¹⁵ Hz; C ≈ 2178; lifetime 11 µs | [read pp.1, 4] |
  | g/FSR | ≈26 % | [read p.5] |
  | hybrid decay (fit) | 0.25 MHz against (κ_a + κ_b)/2 = 0.245 MHz | [read S p.3] |
  | oscillation period | T = π/g_n0 ≈ 0.21 µs | [read S p.3]; π/(2π · 2.4 MHz) = 0.208 µs [derived] |
  | Q of the thickness modes | 10⁴-10⁶ | [read off Fig. 2(c), log axis] |
  | g_n0,3D (parallel plates) | 2π × 1.9 MHz | [read S p.2] |
  | g_n0,max (field in the AlN) | 2π × 50 MHz | [read S p.2] |
  | t_e (Ouroboros), η | ≈184 µm, η ≳ 0.8 | [read S p.3] |
  | time-domain fit (S Table I) | A2 = 0.88/0.86/1.01, B1 = 1.06/1.10/0.78, B2 = 0.22, κ/2π-like 0.25, κ_B1/2π = 0.032, f_bg = 10.1712 GHz, … for f_p = 10.1732/10.1737/10.1742 GHz | [read S p.4, Table I] (little use) |

- **Missing or ambiguous.** e33, ε_r,AlN, ρ, ε_r,Si, ε_r,sapphire (g ∝ e33/√(ερ)); ρ of AlN or Si (20 % in g; Si
  implied). The oxide's thickness: frequencies, hardly g (d ≪ t; near the optimum the [1 − cos] factor is second
  order). The Ouroboros beyond R_C, w, s; the gap d0 ("a few µm" or "∼10 µm": 3 → 10 µm changes t_e by ~60 of 184 µm,
  ≈15 % in g). Lateral trapping (δv/v, ref. 41) only through η. κ are half widths.
- **First target**: g_n0,3D = 2π × 1.9 MHz with e33 = 1.55, ε_r,AlN/ε_r,Si = 9/11.7, ρ = 2329 (S Eq. 12, or a 1D
  thickness model of AlN 550 nm on Si 500 µm between plates); the FSR = v/2t and the 20 GHz period of the envelope.
  The Ouroboros's 2.4 MHz needs a 3D EM model the paper does not pin down.

### Chu et al., Science 358, 199 (2017), [doi 10.1126/science.aao1511](https://doi.org/10.1126/science.aao1511)

For `benchmarks.hbar` (`run_chu`). Zotero 3QYHLXWZ: main text (Science pp. 199-202, cited p.N of 4) and supplementary
materials aao1511_chu_sm.pdf (15 pages, S p.N). The SEM of Fig. 1A measured at 600 dpi.

- **Device.** A 3D transmon on sapphire; one of its two Al pads covers a 200 µm-diameter, ≈0.9 µm thick c-axis AlN
  disk. The AlN's top and the sapphire's bottom face form a phononic Fabry-Pérot (HBAR) of longitudinal thickness
  modes: FSR 13.2 MHz, l ≈ 503 at 6.65 GHz [read p.1-2]. The qubit sits in a copper rectangular cavity (9.164 GHz),
  flux-tuned by an external coil [read p.2].
- **Models** [read S §5-6]: fictitious-cylinder modes s_l,m = β_l,m sin(lπz/h) J0(2 j_0,m r/d) under the disk, g_l,m
  from an overlap with a uniform qubit field E0 in the AlN (Eq. S4), frequencies by Eq. S2, and a QuTiP simulation of
  vacuum Rabi oscillations with m = 0...3 (Eq. S5, phenomenological lifetimes); a semi-infinite cylinder (a = 2 mm) for
  diffraction loss, T1 ≈ 4 µs and T2 ≈ 7 µs (Eqs. S6-S10, Fig. S6); Fourier beam propagation (Fox-Li type) with the
  protruding disk for the transverse spacings (Figs. S7, S8); "electromagnetic simulations of a transmon" give E(x),
  only E0 = 2.9 × 10⁻² V/m reported, no software or details [read p.2; S p.7].
- **Materials.**
  - AlN ≈900 nm: a 1 µm film (MTI AN-AT-50-U-1000-C2-US) thinned by RIE [read S p.2; Fig. 1A caption]; c axis
    normal, XRD (002) FWHM < 20 arcsec, RMS roughness 0.78 nm [read S p.2, Fig. S1]. In the g estimate c33 = 390 GPa,
    d0 = d33 = 1 pm/V [read S p.7]; beam propagation v_l,AlN = 11008 m/s [read S p.10, Fig. S7]; thickness
    "approximately λ_a/2" [read S p.7].
  - Sapphire h = 420 µm (measured) [read p.2]; cut not stated, the longitudinal 1.11 × 10⁴ m/s fits c-axis normal
    [derived]. v_l = 1.11 × 10⁴ m/s (fitted to the FSR, Fig. S2d); effective transverse v_t = 8.78 × 10³ m/s ("not
    simply the transverse sound velocity, but an effective value obtained by fitting the acoustic dispersion surface")
    [read S p.7]; beam propagation v_l = 11110 m/s, v_t = 6056 m/s [read S p.10].
  - Al pads and SQUID: thickness not stated; Al/AlOx/Al Dolan-bridge junctions, two nominally equal in a SQUID [read S
    p.2]. Copper cavity f_c = 9.164 GHz [read S p.3].
- **Geometry.**

  | Quantity | Value | Source |
  | --- | --- | --- |
  | AlN disk | d = 200 µm (radius 100 µm), ≈900 nm thick | [read Fig. 1A; S Fig. S4] |
  | substrate | h = 420 µm | [read p.2] |
  | acoustic wavelength | λ = 2h/l ≈ 1.7 µm (1.67 µm at l = 503) | [read Fig. 1B; derived] |
  | transmon pads | two rectangular Al pads ≈530 µm (along the qubit's axis) × ≈300 µm, tapering over ≈30 µm into narrow leads to a central SQUID | [read off Fig. 1A: horizontal scale from the 100 µm bar (149 px) and the 200 µm disk (301 px), ±3 %; tilted ≈35° (disk aspect 248/301 = 0.82), vertical corrected by 1/0.82, ±8 %] |
  | pad to pad (inner edges, before the tapers) | ≈250 µm | [read off Fig. 1A: ±5 %] |
  | disk position | centred across the pad's width; centre ≈252 µm from the left pad's outer end, ≈13 µm outboard of the pad's centre | [read off Fig. 1A: ±10 µm] |
  | electrode over the disk | the Al pad covers the disk and its edges; no bottom electrode: the field closes through the sapphire to the other pad and the cavity | [read S p.2; Fig. 1B] |
  | model cylinder (Eq. S1) | d = 200 µm, height h | [read S p.6] |
  | semi-infinite model | radius a/2 = 2 mm ("go to zero at r = 2 mm") | [read S Fig. S4 caption] |
  | beam-propagation domain | a cylinder 1 mm across, 420 µm high, AlN 900 nm × 200 µm on one face, absorbing rim | [read S Fig. S7] |

- **Electrical.** Transmon at zero flux: E_ge/h = 6.684 GHz, E_C/h = 321 MHz (from the anharmonicity), E_J/h = 17 GHz
  [read S Table S1]; C_Σ = e²/(2E_C) ≈ 60 fF, V_zpf = √(ħω/2C_Σ) ≈ 6 µV [derived]. Dispersive readout through the
  9.164 GHz cavity with a Josephson parametric converter, χ/2π = 5.3 MHz [read S Table S1; p.2]. The phonons couple
  through the AlN under one pad, E ≡ E3 normal to the surface; the qubit is tuned onto each mode by flux or by an AC
  Stark drive detuned 100 MHz from the cavity [read p.3].
- **g** [read p.2; S pp.6-7]:
  - H = −∫ σ s dV, σ = c33 d33 E (the 33 components alone); quantising E(x)(a + a†) and s(x)(b + b†) against
    H_int = −ħg(a b† + a† b) gives ħg = ∫ c33 d33(x) E(x) s(x) dV.
  - Modes [read S Eqs. S1-S3]: s_l,m = β_l,m sin(lπz/h) J0(2 j_0,m r/d); ω_l,m = √((lπ/h)² v_l² + (2 j_0,m/d)² v_t²);
    β_l,m = √(ħω_l,m / (π h c33 ∫ J0²(2 j_0,m r/d) r dr)), normalised to a total energy ħω.
  - ħ g_l,m = 2 c33 d0 E0 λ_a β_l,m ∫₀^{d/2} J0(2 j_0,m r/d) r dr [read S Eq. S4], for E0 uniform in the AlN, d33 = d0
    in the disk, the AlN ≈ λ_a/2.
  - Inputs: v_l = 1.11 × 10⁴ m/s, v_t = 8.78 × 10³ m/s, c33 = 390 GPa, d0 = 1 pm/V, E0 = 2.9 × 10⁻² V/m ("an
    approximate value taken from simulations"): "g ∼ 2π × 300 kHz" [read S p.7]. Recomputed with λ_a = 2πv_l/ω (the
    sapphire's wavelength): g_503,0/2π = 310.2 kHz; g_503,1 = −135 kHz at +0.363 MHz, g_503,2 = +86 kHz at +1.015 MHz,
    g_503,3 = −63 kHz at +1.957 MHz [derived; offsets 0.36262, 1.01496 MHz]. Fig. S4a (blue) plots these × 0.85:
    ≈260, −115, +73, −54 kHz at 0, 0.36, 1.0 and 1.95 MHz [read off Fig. S4a: ±10 kHz].
  - The measured g: all g_l,m scaled by one factor until the simulated vacuum-Rabi map matches; "multiplying the
    quantity d0 c33 E0 by a factor of 0.85" gives g_l,0 = 2π × 260 kHz [read S p.7-8].
  - m_eff = 9 µg, x_ZPF = 4 × 10⁻¹⁹ m, "rough estimates" [read S Table S1]; √(ħ/(2mω)) at 9 µg and 6.65 GHz gives
    3.7 × 10⁻¹⁹ m [derived].
  - γ (qubit) and κ (HBAR) are energy decay rates (1/T1), C = g²/(γκ): 260²/(27 · 9.4) = 266 ≈ 260 quoted, κ/2π =
    1/(2π · 17 µs) = 9.4 kHz, γ/2π = 1/(2π · 6 µs) = 26.5 kHz [derived].
  - A uniform piston over the 100 µm-radius disk instead of J0 gives 2π × 373 kHz in the same constants [derived].
- **Targets.**

  | Quantity | Value | Source |
  | --- | --- | --- |
  | g (m = 0, l = 503), measured | 2π × (260 ± 10) kHz | [read p.2-3] |
  | g, model before × 0.85 | 2π × ~300 kHz (310 recomputed) | [read S p.7; derived] |
  | transverse modes, measured | m = 1 at ν0 + 0.34 MHz, m = 2 at ν0 + 1.0 MHz, ν0 = 6.65235 GHz (l = 503) | [read Fig. 2A labels] |
  | transverse modes, model (Eq. S2) | +0.363, +1.015, +1.957 MHz (m = 1, 2, 3) | [derived] |
  | FSR | 13.2 MHz (v_l = 1.11 × 10⁴ m/s, h = 420 µm) | [read p.2; S Table S1] |
  | l_max, f_max | 505, 6.678 GHz (m = 0) | [read Fig. 2 caption; S Table S1] |
  | l = 503, m = 0 | ≈6.65 GHz (model); ν0 = 6.65235 GHz measured | [read p.2; Fig. 2] |
  | another mode set | l = 429 (= l_max − 76), Fig. S2 | [read S p.3] |
  | qubit T1 (off resonance) | 6 µs (γ/2π = 27 kHz) | [read p.2; S Table S1] |
  | phonon T1 | 17 ± 1 µs, Q = 7.1 × 10⁵ (κ/2π = 9.4 kHz) | [read p.3]; ωT1 = 7.1 × 10⁵ [derived] |
  | phonon T2 | 27 ± 1 µs | [read p.3] |
  | m = 0/m = 1 beat in T1 | 2π × (340 ± 10) kHz | [read p.3] |
  | cooperativity | 260 | [read p.1] |
  | ground-state population | qubit 92 %; after a swap 98 % (a lower bound on the phonon's) | [read p.3] |
  | diffraction-limited T1, T2 (model) | ≈4 µs, ≈7 µs | [read S Fig. S6 caption] |
  | χ/2π | 5.3 MHz | [read S Table S1] |
  | fast oscillation in T1 against swap | ≈3 MHz (the qubit's detuning during the delay) | [read S p.5] |

- **Missing or ambiguous.**
  - E0: a number only, no EM geometry, peak or rms not said. Recomputing it from the pads (±5-8 % read), the cavity
    and the ε of AlN and sapphire: ±20-30 % on g from this alone.
  - d0 = 1 pm/V is far below AlN's d33 (≈5 pm/V), and c33 d0 = 0.39 C/m² well below e33 ≈ 1.5 C/m²: what is fitted
    is c33 d0 E0 × 0.85 = 9.6 × 10⁻³ Pa per zero-point field. With real e33 and a computed E_zpf only g = 260 kHz can be
    matched, not their intermediates: 260 kHz the physical target, 310 kHz the formula's.
  - The sapphire's cut and anisotropy (velocities fit c axis); v_t = 8.78 km/s is a paraxial fit, not a material
    constant.
  - 900 nm AlN against λ_AlN/2 ≈ 0.83 µm at 6.65 GHz (Eq. S4 assumes λ_a/2; second order near the optimum); sapphire
    etched during the thinning (S p.2) leaves a step of unknown height around the disk. Al pad thickness (little
    effect). Transverse confinement by the AlN step changes the modes with l (Figs. S2e, S8), not in the simple model.
- **First target**: Eqs. S1-S4 (no FE): g_503,0 = 2π × 310 kHz (× 0.85 → 264 kHz), offsets +0.36 and +1.02 MHz; then a
  1D thickness model of 0.9 µm AlN on 420 µm sapphire (FSR, g per area for a uniform E0). An axisymmetric FE model
  (1 mm × 420 µm at λ ≈ 1.7 µm) is impractical, which is why the paper uses paraxial models.

## Part 9. Cooldown stress (16 December 2026)

Al films on Si cooled to mK, for `benchmarks.pla2018`, `conti2024` and `youssefi2025`, and the thermal expansion data
of `materials` (`silicon_expansions`, `metal_expansion`, `silica_expansion`). Pla 2018 and Conti 2024 were read in
the PDFs of the group's Zotero library. Youssefi 2025 was read in its arXiv HTML (v2). Tags as in Part 8. What
phofo_sim gives against them is in VALIDATION.md, "Cooldown stress: aluminium and oxide on silicon".

### Pla et al., Phys. Rev. Applied 9, 044014 (2018), [doi 10.1103/PhysRevApplied.9.044014](https://doi.org/10.1103/PhysRevApplied.9.044014)

- **Device** [read Sec. VI, Fig. 10]: an Al wire 5 µm wide and 50 nm thick on natural Si, along [110]. Bi donors are
  implanted 50 to 150 nm deep. The device is measured at 20 mK.
- **Their model** [read Sec. VI]: finite elements, the Al stress-free at room temperature, cooled to 20 mK. The cited
  data:
  - Si expansion: Swenson 1983;
  - Al expansion: Nix & MacNair 1941, Fang & Lo 2000;
  - Si stiffness: Hopcroft 2010, 165.7, 63.9, 79.6 GPa.
- **Not given**: the Al's elastic constants, the size of the substrate, the conditions at its sides and bottom.
  Here:
  - Al: 70 GPa, ν 0.33 [guess: Ranjan 2021 Table II];
  - Si: 30 µm deep and 30 µm out, clamped there;
  - plane strain.
- **Fig. 10** [read off: ±0.06e-4, a colour-banded map; the wire's edge at 2.41 µm in the figure]: ε_⊥, ε_zz and
  |ε_⊥z| in 1e-4 at distance d from the centre and depth z. The values are in `pla2018.FIGURE_10`:

  | d, z (µm) | ε_⊥ | ε_zz | \|ε_⊥z\| |
  | --- | --- | --- | --- |
  | 0, 0.1 / 0.3 / 0.6 | −0.52 | 0.17 | 0 |
  | 1, 0.1 | −0.62 | 0.23 | 0 |
  | 1, 0.3 | −0.56 | 0.17 | 0.10 |
  | 2, 0.1 | −1.71 | 0.33 | 0.62 |
  | 2, 0.3 | −0.45 | −0.32 | 0.58 |
  | 3, 0.1 | 0.81 | −0.27 | 0.18 |
  | 3, 0.3 | 0.48 | −0.03 | 0.37 |
  | 4, 0.1 / 0.3 | 0.24 | −0.07 | 0 |
  | 5, 0.1 / 0.3 | 0.12 | −0.03 | 0 |

- **Frame** [derived]: the cubic-frame strains of the figure are turned to the wire's frame:
  - ε_⊥ = (ε11 + ε22)/2 ± ε12;
  - |ε_⊥z| = √2 |ε23|.

### Conti et al., arXiv 2408.17382 (2024), [arXiv](https://arxiv.org/abs/2408.17382)

- **Device** [read Methods, Fig. 4]:
  - float-zone Si;
  - 11 nm SiO2 grown at 950 °C;
  - 30 nm Al contacts thermally evaporated at 300 °C;
  - P implanted 150 nm deep;
  - measured at 3 K.
- **Layout** [read off Fig. 4b]: the contacts are 50 µm along x (|x| ≤ 25), at 10 ≤ |y| ≤ 20 µm. Each has a 10 µm
  wide lead (|x| ≤ 5) beyond |y| = 20. The gap is |y| < 10.
- **Calibration** [read Table I, Eq. 4]: σ_v ≈ C ΔE, with C = 34(3) GPa/eV.
- **Their model**: finite elements, the oxide and the Al from their growth temperatures to 3 K. The cited data:
  - Si: Watanabe 2004, Middelmann 2015;
  - Al: Kroeger & Swenson 1977, Wilson 1941;
  - SiO2: White 1973, Hahn 1972.
- **Not given**: the elastic constants, the orientation, the domain and its conditions, the depth of the maps, whether
  the oxide is patterned.
- **σ_v in MPa** [read off Fig. 4: a logarithmic colour bar, ±10%]:
  - FEM along y = 0 at x = 0, 5, 10, 15, 20, 24, 25 µm: 0.84, 0.84, 0.78, 0.72, 0.61, 0.41, 0.37.
  - Measured at the same x: 1.02, 0.98, 0.93, 0.79–0.95, 0.62–0.71, 0.47–0.61, 0.45–0.61. The benchmark takes
    0.87 at 15 µm and 0.665 at 20 µm.
  - FEM along x = 0 at y = 0, 2, 4, 5, 6, 7, 8, 9, 9.5 µm: 0.84, 0.9, 1.09, 1.24, 1.5, 2.05, 3.0, 7.1, 14.
  - Measured along x = 0: flat at 0.92–1.06.
  - The 20 × 10 µm device at its centre: measured 0.75, FEM 0.61.

### Youssefi et al., arXiv 2501.03211 (2025), [arXiv](https://arxiv.org/abs/2501.03211)

- **Device** [read Sec. 3]:
  - Al top plates 150 to 200 nm thick (200 nm typical) over trenches in a 523 µm Si wafer;
  - the drums crack above a clamp ratio of 4;
  - Plassys evaporation for the drums.
- **Tension** [read Fig. 13b, Eq. 2]: the fundamental against the trench radius R (60 to 100 µm, 1.5 to 2.5 MHz) fits
  f = (2.405 / 2πR) √(σ/ρ), with ρ = 2700 kg/m³, at σ = 350 MPa ± 10%, at 10 mK.
- **Frequency** [read Fig. 14, SI Fig. S1]: 103 drums of R = 70 µm average 2 MHz.
- **Room-temperature film stress** [read SI 7.1, from wafer bow and Stoney]:
  - e-beam evaporated 200 nm: about −50 MPa;
  - Plassys: "minor tensile", no value;
  - sputtered at 20, 100, 200, 250, 350 °C: −53, 35, 41, 47, 61 MPa;
  - after an anneal: about +200 MPa.
- **Their estimate** [read SI 7.2, Eq. 1]: σ = σ_RT + ∫ Y (α_Al − α_Si) dT ≈ σ_RT + 300 MPa. This is the uniaxial Y,
  without the 1/(1 − ν) of a film held in its plane [derived].

### Thermal expansion

The values below are ΔL/L relative to 293 K. Where a fit's intercept is printed it is shifted to 0 at 293.15 K
[derived].

- **Al**:
  - below 293 K: NBS Monograph 29 (Corruccini & Gniewek 1961) Table 2.1, 10⁵ (L₂₉₃ − L_T)/L₂₉₃ = 415 at 0 to 20 K;
    410 at 50 K; 370 at 100 K; 201 at 200 K; 45 at 273 K.
  - above 293 K: TPRC vol. 12 Table 1R, the fit for 300 to 900 K:
    0.018 + 2.364e-3 (T − 300) + 4.164e-7 (T − 300)² + 8.270e-10 (T − 300)³ %.
  - TPRC's 5 to 300 K fit gives −0.4224% at 4 K, 1% off its own table (−0.418% at 5 K), and is not used.
  - Cross-check: NIST's 6061 fit gives −0.415% below 18 K.
- **Au, Nb, Ti**: TPRC vol. 12 Tables 19R, 35R, 57R (polycrystalline Ti). Their tables are used to 50 K (Ti: 100 K)
  and their fits above, each in `metals._EXPANSION_DATA`. From 293 to 5 K: −0.327%, −0.147%, −0.153%.
- **SiO2**: TPRC vol. 13 Table 76R, ±3%, three glasses (`oxide._GLASSES`), each a cubic in T for 80 to 293 K and
  above. Type II quenched from 1300 K is the default, as the glass nearest a thermal oxide. Below 80 K the shape is
  Gibbons 1959 (TPRC Data Table 76, curve 36), its strain relative to 80 K added to the glass's value at 80 K. The
  sources disagree by up to 6e-5 below 180 K.
- **SiO2 elastic constants**: Corning HPFS 7980, E = 72.7 GPa, ν = 0.16, ρ = 2201 kg/m³, from Corning's data sheet
  as SPI Supplies and UQG Optics reproduce it. Corning's 2025 brochure gives 73 GPa.

### The NIST drums: Teufel 2011, Palomaki 2013, Lecocq 2015, Peterson 2019, Kotler 2021; Cicak 2009, 2010

Read in the PDFs of the group's Zotero library on 16 December 2026: the main texts, and the SI of Lecocq 2015. The
SIs of Teufel 2011b, Palomaki 2013, Peterson 2019 and Kotler 2021 are not in the library; Kotler's SM was read on
arXiv (2004.05515).

- **Process** [read Cicak et al., APL 96, 093502 (2010), p. 093502-1 and Fig. 1; Lecocq 2015 SI Fig. S6]:
  - the bottom plate: polycrystalline Al, 100 nm, sputtered on a sapphire wafer;
  - a 200 nm sacrificial layer: sputtered Nb or Si, or PECVD SiNx (SiNx in Lecocq 2015);
  - the top plate: Al, 100 nm, sputtered over it;
  - released by an isotropic high-pressure SF6 plasma.
  - No temperatures are given for any step, and no sapphire cut.
- **The gap when cold**:
  - Cicak 2010: C is about 4 times the design value, "film stress during fabrication and thermal contractions during
    cooldown reduce d" [read p. 093502-2];
  - Lecocq 2015: d = 40 nm [read SI Table S1];
  - Kotler 2021: 200 nm nominal, 35 to 50 nm cold, "can be very different" between designs [read arXiv SM 3.1].
- **The drums**:

  | paper | diameter | thickness | f₀₁ (MHz) | T | location |
  | --- | --- | --- | --- | --- | --- |
  | Teufel 2011a, Nature 471, 204 | 15 µm | 100 nm | 10.69 | 40 mK | main text, Fig. 1 |
  | Teufel 2011b, Nature 475, 359 | 15 µm | 100 nm | 10.56 | 15-20 mK | p. 359, Fig. 1a |
  | Palomaki 2013, Nature 495, 210 | 15 µm | 100 nm | 10.5 | 15-25 mK | p. 210 |
  | Lecocq 2015, Nat. Phys. 11, 635 | r = 8.25 µm | 100 nm [read SI Fig. S6] | 15.9 | 25 mK | Fig. 1; SI Table S1 |
  | Peterson 2019, PRL 123, 247701 | 20 µm | [guess: 100 nm] | 9.696 | 16 mK | p. 247701-3 |

- **Masses**: 48 pg for the 15 µm drums (a full 100 nm disk is 47.7 pg [derived]); 52 pg for Lecocq's.
- **Lecocq 2015's tension**: "membrane tension 320 MPa", next to the radius and the mass in SI Table S1. It equals
  ρ (2π f r / j₀₁)², the membrane formula: 317 MPa [derived].
- **Peterson 2019's modes** [read off Fig. 5 at 200 dpi: 24 px per MHz, ±0.1 MHz]: 9.7, 15.5, 16.1, 21.5 and
  23.7 MHz. The text says "the first four higher-order vibrational modes".
- **The clamp**: the papers give the drum's diameter, never the clamp's shape. Lecocq 2016, Peterson 2019 and Kotler
  2021 show a ring of holes around the drum in their micrographs.
- **Sapphire's expansion** [read NIST SCD record Z00627: White & Roberts, High Temp.-High Press. 15, 321 (1983)]:
  α along c and in the ab plane, 20 to 1000 K. The record's caution calls them mean coefficients from 293 K; the
  values are the instantaneous α (`materials.sapphire`, comment). Cross-check: Burghartz & Schulz 1994 (Z00625).

## Part 10. Metals with ε(ω) (29 December 2026)

For `plasmon_modes`: modes and driven solves with ε at their own frequency (``dispersive=True``). Both papers take
exp(-iωt); a wavelength 2πc/ω̃ then has a positive imaginary part, and Q = Re λ̃ / (2 Im λ̃).

### Lalanne et al., JOSA A 36, 686 (2019), [doi 10.1364/JOSAA.36.000686](https://doi.org/10.1364/JOSAA.36.000686), [arXiv 1811.11751](https://arxiv.org/abs/1811.11751)

A benchmark of eight solvers of quasinormal modes (Table 1); locations are those of the arXiv version.

- **Example 1, used** (Sec. 3.1, Fig. 2, Table 2) [SIM]: squares of side w = 0.25a on a square lattice a, in air;
  ε = 1 - ω_p²/(ω² + iωγ), ω_p a/2πc = 1, γ = 0.01 ω_p; H along the squares; the lowest mode at k_x = 0.5 π/a, k_y = 0
  (Fig. 2's caption). ω̃a/2πc: FMM1 0.23107438 - 0.0001445244i, FMM2 0.23107368 - 0.0001440116i, FMM3 (extrapolated)
  0.23107371 - 0.0001440087i, FEM1 0.23107370 - 0.0001440083i, FEM2 0.23107047 - 0.0001441258i, FEM3
  0.23107349 - 0.0001440188i, FEM4 0.23107496 - 0.0001439568i. The normalized H at a square's middle is also in the table; not
  compared (the standing wave between mirrors is another normalization).
- **Example 3, the cylinder used** (Sec. 3.3, Fig. 7, Table 6) [SIM]: silver, 70 nm across and 65 nm high, on 8 nm of polymer
  (n = 1.5) on gold. Silver: ε = 1 - ω_p²/(ω² + iωγ), 2πc/ω_p = 138 nm, γ = 0.0023 ω_p. Gold: ε = 6 - ω₁²/(ω² + iωγ₁)
  - (3/2) ω₂²/(ω² - ω₂² + iωγ₂), ω₁ = 1.317 × 10¹⁶, γ₁ = 6.216 × 10¹³, ω₂ = 4.572 × 10¹⁵, γ₂ = 1.332 × 10¹⁵ rad/s
  (Fig. 7a, printed for exp(+iωt)). λ̃ (µm) and Ṽ (10⁻⁴ µm³) of the magnetic-dipole mode: FMM1 0.66369 + 0.01480i, 0.645 +
  0.0427i; FMM3 (extrapolated) 0.663557 + 0.0146866i, 0.63898 + 0.04616i; FEM1 0.66356 + 0.014687i, 0.6420 + 0.045631i; FEM3
  0.6644 + 0.01452i, 0.58 + 0.0400i; FD 0.6753 + 0.0150i, 0.523 + 0.040i.
  - **The place of the dipole**: along z, in the middle of the film, 25√2 nm from the axis. The angle is not printed. Fig. 7b
    has the cube's at x = y = 25 nm, at 45° to its two modes [derived: the same here, for on the axis of one mode Ṽ is half as
    large, 0.31, which no code has; a mode as e^{iφ} gives the value at 45° at every angle].
  - **Not used**: the cube of 65 nm with corners rounded to 4 nm (Table 4: 0.66501 to 0.66585 + 0.0154 to 0.0156i by four FEM
    codes) and with sharp ones (Table 5).
- **Example 2, not used** (Sec. 3.2, Table 3): a free-standing gold membrane with a periodic row of slits.

### Sauvan et al., PRL 110, 237401 (2013), [doi 10.1103/PhysRevLett.110.237401](https://doi.org/10.1103/PhysRevLett.110.237401), [arXiv 1304.8110](https://arxiv.org/abs/1304.8110)

- **Gold** (p. 4): ε = 1 - ω_p²/(ω² + iωγ), ω_p = 1.26 × 10¹⁶ s⁻¹, γ = 1.41 × 10¹⁴ s⁻¹.
- **The rod** (Fig. 2) [SIM]: a cylinder, D = 30 nm, L = 100 nm, in n = 1.5; 2πc/ω̃ = 920 + 47i nm; for a dipole on the axis
  and along it, 10 nm from the end, V = (5 - 0.4i) λ³/10⁴ (p. 4). phofo_sim's Ṽ is the same definition (their Eq. 9).
- **The decay rate beside it** [fig]: the circles of Fig. 2b, their fully vectorial solution, read at 400 dpi (1.78 px per
  unit, 1.19 px per nm, so ±2 and ±1 nm): 147 at 870 nm, 346 at 905, 417 at 924, 343 at 950, 251 at 970, 162 at 1000, 94 at
  1050, 44 at 1200.
- **A sphere** (supplement, caption of Table S1): radius 100 nm in air, the same gold, 2πc/ω̃ = 0.607 + 0.239i µm.
- **Two rods** (Fig. 3), not used: 20 × 80 and 85 × 145 nm, 45 nm apart: 933 + 77i and 958 + 108i nm.

### Metals with ε(ω), read but not used

Gold rods with Sauvan's or nearly his parameters, computed with FDTD or by a dipole's response, to two or three digits:
Ge & Hughes ([arXiv 1501.05868](https://arxiv.org/abs/1501.05868)), two rods of 30 × 100 nm end to end 20 nm apart in line,
291.06 - 20.28i THz; Kamandar Dezfouli & Hughes ([arXiv 1801.03837](https://arxiv.org/abs/1801.03837)), a cuboid of
30 × 100 × 30 nm in n = 1.5, 1.46 - 0.09i eV, and two of them 20 nm apart, 1.29 - 0.11i eV.
