# References

The papers, books and reports whose methods meshio++ implements, or which its documentation cites by author and year. A page links the entry here instead of repeating it. Format specifications are not here: each format's page names its own.

An entry is one line: its key, the authors, the title, the venue with volume, issue and pages, the year, and a DOI or arXiv identifier when one was found; those without either are mostly reports, dissertations and workshop papers. The details were collected from search results and publishers' listings; `python tools/check_bib.py doc/references.md` compares every DOI's registered title and year with the entry, and the `paper` workflow runs it. With `--offline` (the `lint` job) it checks the lines' form and that every author-and-year mention in the documentation has an entry ([static analysis](./static_analysis.md#references)).

## A

- <a id="abdelkader-et-al-2020"></a>**Abdelkader et al. 2020**: A. Abdelkader, C. L. Bajaj, M. S. Ebeida, A. H. Mahmoud, S. A. Mitchell, J. D. Owens and A. A. Rushdi, *VoroCrust: Voronoi meshing without clipping*, ACM Transactions on Graphics 39(3), 23, 2020. [arXiv:1902.08767](https://arxiv.org/abs/1902.08767).
- <a id="akenine-moller-2001"></a>**Akenine-Möller 2001**: T. Akenine-Möller, *Fast 3D triangle-box overlap testing*, Journal of Graphics Tools 6(1), 29–33, 2001. [doi:10.1080/10867651.2001.10487535](https://doi.org/10.1080/10867651.2001.10487535).
- <a id="alliez-et-al-2005"></a>**Alliez et al. 2005**: P. Alliez, D. Cohen-Steiner, M. Yvinec and M. Desbrun, *Variational tetrahedral meshing*, ACM Transactions on Graphics 24(3), 617–625, 2005. [doi:10.1145/1073204.1073238](https://doi.org/10.1145/1073204.1073238).
- <a id="amenta-et-al-2003"></a>**Amenta et al. 2003**: N. Amenta, S. Choi and G. Rote, *Incremental constructions con BRIO*, 19th ACM Symposium on Computational Geometry, 211–219, 2003. [doi:10.1145/777792.777824](https://doi.org/10.1145/777792.777824).
- <a id="anglada-1997"></a>**Anglada 1997**: M. V. Anglada, *An improved incremental algorithm for constructing restricted Delaunay triangulations*, Computers & Graphics 21(2), 215–223, 1997. [doi:10.1016/S0097-8493(96)00085-4](https://doi.org/10.1016/S0097-8493%2896%2900085-4).
- <a id="attene-2010"></a>**Attene 2010**: M. Attene, *A lightweight approach to repairing digitized polygon meshes*, The Visual Computer 26, 1393–1406, 2010. [doi:10.1007/s00371-010-0416-3](https://doi.org/10.1007/s00371-010-0416-3).
- <a id="attene-2020"></a>**Attene 2020**: M. Attene, *Indirect predicates for geometric constructions*, Computer-Aided Design 126, 102856, 2020. [doi:10.1016/j.cad.2020.102856](https://doi.org/10.1016/j.cad.2020.102856).
- <a id="aubry-and-lohner-2008"></a>**Aubry and Löhner 2008**: R. Aubry and R. Löhner, *On the 'most normal' normal*, Communications in Numerical Methods in Engineering 24(12), 1641–1652, 2008. [doi:10.1002/cnm.1056](https://doi.org/10.1002/cnm.1056).
- <a id="aubry-and-lohner-2009"></a>**Aubry and Löhner 2009**: R. Aubry and R. Löhner, *Generation of viscous grids at ridges and corners*, International Journal for Numerical Methods in Engineering 77(9), 1247–1289, 2009. [doi:10.1002/nme.2446](https://doi.org/10.1002/nme.2446).

## B

- <a id="barill-et-al-2018"></a>**Barill et al. 2018**: G. Barill, N. G. Dickson, R. Schmidt, D. I. W. Levin and A. Jacobson, *Fast winding numbers for soups and clouds*, ACM Transactions on Graphics 37(4), 43, 2018. [doi:10.1145/3197517.3201337](https://doi.org/10.1145/3197517.3201337).
- <a id="blacker-1996"></a>**Blacker 1996**: T. D. Blacker, *The Cooper tool*, 5th International Meshing Roundtable, 13–30, 1996.
- <a id="blacker-and-stephenson-1991"></a>**Blacker and Stephenson 1991**: T. D. Blacker and M. B. Stephenson, *Paving: a new approach to automated quadrilateral mesh generation*, International Journal for Numerical Methods in Engineering 32(4), 811–847, 1991. [doi:10.1002/nme.1620320410](https://doi.org/10.1002/nme.1620320410).
- <a id="bobenko-and-springborn-2007"></a>**Bobenko and Springborn 2007**: A. I. Bobenko and B. A. Springborn, *A discrete Laplace–Beltrami operator for simplicial surfaces*, Discrete & Computational Geometry 38, 740–756, 2007. [doi:10.1007/s00454-007-9006-1](https://doi.org/10.1007/s00454-007-9006-1).
- <a id="boissonnat-and-oudot-2005"></a>**Boissonnat and Oudot 2005**: J.-D. Boissonnat and S. Oudot, *Provably good sampling and meshing of surfaces*, Graphical Models 67(5), 405–451, 2005.
- <a id="bommes-et-al-2013"></a>**Bommes et al. 2013**: D. Bommes, B. Lévy, N. Pietroni, E. Puppo, C. Silva, M. Tarini and D. Zorin, *Quad-mesh generation and processing: a survey*, Computer Graphics Forum 32(6), 51–76, 2013. [doi:10.1111/cgf.12014](https://doi.org/10.1111/cgf.12014).
- <a id="borden-et-al-2011"></a>**Borden et al. 2011**: M. J. Borden, M. A. Scott, J. A. Evans and T. J. R. Hughes, *Isogeometric finite element data structures based on Bézier extraction of NURBS*, International Journal for Numerical Methods in Engineering 87(1–5), 15–47, 2011. [doi:10.1002/nme.2968](https://doi.org/10.1002/nme.2968).
- <a id="borouchaki-and-frey-1998"></a>**Borouchaki and Frey 1998**: H. Borouchaki and P. J. Frey, *Adaptive triangular–quadrilateral mesh generation*, International Journal for Numerical Methods in Engineering 41(5), 915–934, 1998. [doi:10.1002/(SICI)1097-0207(19980315)41:5&lt;915::AID-NME318&gt;3.0.CO;2-Y](https://doi.org/10.1002/%28SICI%291097-0207%2819980315%2941:5%3C915::AID-NME318%3E3.0.CO;2-Y).
- <a id="borouchaki-et-al-1997"></a>**Borouchaki et al. 1997**: H. Borouchaki, P. L. George, F. Hecht, P. Laug and E. Saltel, *Delaunay mesh generation governed by metric specifications. Part I. Algorithms*, Finite Elements in Analysis and Design 25(1–2), 61–83, 1997. [doi:10.1016/S0168-874X(96)00057-1](https://doi.org/10.1016/S0168-874X%2896%2900057-1).
- <a id="borouchaki-et-al-1998"></a>**Borouchaki et al. 1998**: H. Borouchaki, F. Hecht and P. J. Frey, *Mesh gradation control*, International Journal for Numerical Methods in Engineering 43(6), 1143–1165, 1998. [doi:10.1002/(SICI)1097-0207(19981130)43:6&lt;1143::AID-NME470&gt;3.3.CO;2-9](https://doi.org/10.1002/%28SICI%291097-0207%2819981130%2943:6%3C1143::AID-NME470%3E3.3.CO;2-9).
- <a id="borouchaki-et-al-2000"></a>**Borouchaki et al. 2000**: H. Borouchaki, P. Laug and P. L. George, *Parametric surface meshing using a combined advancing-front generalized Delaunay approach*, International Journal for Numerical Methods in Engineering 49(1–2), 233–259, 2000.
- <a id="botsch-and-kobbelt-2001"></a>**Botsch and Kobbelt 2001**: M. Botsch and L. Kobbelt, *A robust procedure to eliminate degenerate faces from triangle meshes*, Vision, Modeling and Visualization 2001, 283–290, 2001.
- <a id="botsch-and-kobbelt-2004"></a>**Botsch and Kobbelt 2004**: M. Botsch and L. Kobbelt, *A remeshing approach to multiresolution modeling*, Symposium on Geometry Processing 2004, 189–196, 2004. [doi:10.2312/SGP/SGP04/189-196](https://doi.org/10.2312/SGP/SGP04/189-196).
- <a id="bowyer-1981"></a>**Bowyer 1981**: A. Bowyer, *Computing Dirichlet tessellations*, The Computer Journal 24(2), 162–166, 1981. [doi:10.1093/comjnl/24.2.162](https://doi.org/10.1093/comjnl/24.2.162).
- <a id="bridson-2007"></a>**Bridson 2007**: R. Bridson, *Fast Poisson disk sampling in arbitrary dimensions*, SIGGRAPH 2007 Sketches, 2007. [doi:10.1145/1278780.1278807](https://doi.org/10.1145/1278780.1278807).
- <a id="bronson-et-al-2014"></a>**Bronson et al. 2014**: J. Bronson, J. A. Levine and R. Whitaker, *Lattice cleaving: a multimaterial tetrahedral meshing algorithm with guarantees*, IEEE Transactions on Visualization and Computer Graphics 20(2), 223–237, 2014. [doi:10.1109/TVCG.2013.115](https://doi.org/10.1109/TVCG.2013.115).
- <a id="butlin-and-stops-1996"></a>**Butlin and Stops 1996**: G. Butlin and C. Stops, *CAD data repair*, 5th International Meshing Roundtable, 7–12, 1996.

## C

- <a id="carr-and-ferreira-1995"></a>**Carr and Ferreira 1995**: K. Carr and P. Ferreira, *Verification of form tolerances part I: basic issues, flatness, and straightness*, Precision Engineering 17(2), 131–143, 1995. [doi:10.1016/0141-6359(94)00017-T](https://doi.org/10.1016/0141-6359%2894%2900017-T).
- <a id="catmull-and-clark-1978"></a>**Catmull and Clark 1978**: E. Catmull and J. Clark, *Recursively generated B-spline surfaces on arbitrary topological meshes*, Computer-Aided Design 10(6), 350–355, 1978. [doi:10.1016/0010-4485(78)90110-0](https://doi.org/10.1016/0010-4485%2878%2990110-0).
- <a id="chen-and-medioni-1992"></a>**Chen and Medioni 1992**: Y. Chen and G. Medioni, *Object modelling by registration of multiple range images*, Image and Vision Computing 10(3), 145–155, 1992. [doi:10.1016/0262-8856(92)90066-C](https://doi.org/10.1016/0262-8856%2892%2990066-C).
- <a id="chen-and-xu-2004"></a>**Chen and Xu 2004**: L. Chen and J. Xu, *Optimal Delaunay triangulations*, Journal of Computational Mathematics 22(2), 299–308, 2004.
- <a id="cheng-et-al-2000"></a>**Cheng et al. 2000**: S.-W. Cheng, T. K. Dey, H. Edelsbrunner, M. A. Facello and S.-H. Teng, *Sliver exudation*, Journal of the ACM 47(5), 883–904, 2000. [doi:10.1145/355483.355487](https://doi.org/10.1145/355483.355487).
- <a id="cheng-et-al-2012"></a>**Cheng et al. 2012**: S.-W. Cheng, T. K. Dey and J. R. Shewchuk, *Delaunay Mesh Generation*, CRC Press, 2012.
- <a id="cherchi-et-al-2020"></a>**Cherchi et al. 2020**: G. Cherchi, M. Livesu, R. Scateni and M. Attene, *Fast and robust mesh arrangements using floating-point arithmetic*, ACM Transactions on Graphics 39(6), 250, 2020. [doi:10.1145/3414685.3417818](https://doi.org/10.1145/3414685.3417818).
- <a id="cherchi-et-al-2022"></a>**Cherchi et al. 2022**: G. Cherchi, F. Pellacini, M. Attene and M. Livesu, *Interactive and robust mesh booleans*, ACM Transactions on Graphics 41(6), 248, 2022. [doi:10.1145/3550454.3555460](https://doi.org/10.1145/3550454.3555460).
- <a id="chetverikov-et-al-2002"></a>**Chetverikov et al. 2002**: D. Chetverikov, D. Svirko, D. Stepanov and P. Krsek, *The trimmed iterative closest point algorithm*, 16th International Conference on Pattern Recognition, 545–548, 2002. [doi:10.1109/ICPR.2002.1047997](https://doi.org/10.1109/ICPR.2002.1047997).
- <a id="chew-1989"></a>**Chew 1989**: L. P. Chew, *Guaranteed-quality triangular meshes*, Cornell University, TR 89-983, 1989.
- <a id="chew-1993"></a>**Chew 1993**: L. P. Chew, *Guaranteed-quality mesh generation for curved surfaces*, 9th ACM Symposium on Computational Geometry, 274–280, 1993.
- <a id="chong-et-al-1990"></a>**Chong et al. 1990**: M. S. Chong, A. E. Perry and B. J. Cantwell, *A general classification of three-dimensional flow fields*, Physics of Fluids A 2(5), 765–777, 1990. [doi:10.1063/1.857730](https://doi.org/10.1063/1.857730).
- <a id="cohen-steiner-and-morvan-2003"></a>**Cohen-Steiner and Morvan 2003**: D. Cohen-Steiner and J.-M. Morvan, *Restricted Delaunay triangulations and normal cycle*, 19th ACM Symposium on Computational Geometry, 312–321, 2003. [doi:10.1145/777792.777839](https://doi.org/10.1145/777792.777839).
- <a id="cohen-steiner-et-al-2004"></a>**Cohen-Steiner et al. 2004**: D. Cohen-Steiner, P. Alliez and M. Desbrun, *Variational shape approximation*, ACM Transactions on Graphics 23(3), 905–914, 2004. [doi:10.1145/1015706.1015817](https://doi.org/10.1145/1015706.1015817).

## D

- <a id="dapogny-et-al-2014"></a>**Dapogny et al. 2014**: C. Dapogny, C. Dobrzynski and P. Frey, *Three-dimensional adaptive domain remeshing, implicit domain meshing, and applications to free and moving boundary problems*, Journal of Computational Physics 262, 358–378, 2014. [doi:10.1016/j.jcp.2014.01.005](https://doi.org/10.1016/j.jcp.2014.01.005).
- <a id="diazzi-et-al-2023"></a>**Diazzi et al. 2023**: L. Diazzi, D. Panozzo, A. Vaxman and M. Attene, *Constrained Delaunay tetrahedrization: a robust and practical approach*, ACM Transactions on Graphics 42(6), 181, 2023. [doi:10.1145/3618352](https://doi.org/10.1145/3618352), [arXiv:2309.09805](https://arxiv.org/abs/2309.09805).
- <a id="dombre-et-al-1986"></a>**Dombre et al. 1986**: T. Dombre, U. Frisch, J. M. Greene, M. Hénon, A. Mehr and A. M. Soward, *Chaotic streamlines in the ABC flows*, Journal of Fluid Mechanics 167, 353–391, 1986. [doi:10.1017/S0022112086002859](https://doi.org/10.1017/S0022112086002859).
- <a id="duffy-1982"></a>**Duffy 1982**: M. G. Duffy, *Quadrature over a pyramid or cube of integrands with a singularity at a vertex*, SIAM Journal on Numerical Analysis 19(6), 1260–1262, 1982.
- <a id="dunavant-1985"></a>**Dunavant 1985**: D. A. Dunavant, *High degree efficient symmetrical Gaussian quadrature rules for the triangle*, International Journal for Numerical Methods in Engineering 21(6), 1129–1148, 1985.
- <a id="dunyach-et-al-2013"></a>**Dunyach et al. 2013**: M. Dunyach, D. Vanderhaeghe, L. Barthe and M. Botsch, *Adaptive remeshing for real-time mesh deformation*, Eurographics 2013 Short Papers, 2013. [doi:10.2312/conf/EG2013/short/029-032](https://doi.org/10.2312/conf/EG2013/short/029-032).

## E

- <a id="edelsbrunner-and-mucke-1994"></a>**Edelsbrunner and Mücke 1994**: H. Edelsbrunner and E. P. Mücke, *Three-dimensional alpha shapes*, ACM Transactions on Graphics 13(1), 43–72, 1994. [doi:10.1145/174462.156635](https://doi.org/10.1145/174462.156635).
- <a id="edmonds-1965"></a>**Edmonds 1965**: J. Edmonds, *Paths, trees, and flowers*, Canadian Journal of Mathematics 17, 449–467, 1965. [doi:10.4153/CJM-1965-045-4](https://doi.org/10.4153/CJM-1965-045-4).
- <a id="edmonds-1965b"></a>**Edmonds 1965b**: J. Edmonds, *Maximum matching and a polyhedron with 0,1-vertices*, Journal of Research of the National Bureau of Standards 69B, 1965.

## F

- <a id="field-1988"></a>**Field 1988**: D. A. Field, *Laplacian smoothing and Delaunay triangulations*, Communications in Applied Numerical Methods 4(6), 709–712, 1988. [doi:10.1002/cnm.1630040603](https://doi.org/10.1002/cnm.1630040603).
- <a id="fisher-et-al-2007"></a>**Fisher et al. 2007**: M. Fisher, B. Springborn, P. Schröder and A. I. Bobenko, *An algorithm for the construction of intrinsic Delaunay triangulations with applications to digital geometry processing*, Computing 81, 199–213, 2007. [doi:10.1007/s00607-007-0249-8](https://doi.org/10.1007/s00607-007-0249-8).
- <a id="floater-2003"></a>**Floater 2003**: M. S. Floater, *Mean value coordinates*, Computer Aided Geometric Design 20(1), 19–27, 2003. [doi:10.1016/S0167-8396(03)00002-5](https://doi.org/10.1016/S0167-8396%2803%2900002-5).
- <a id="freitag-and-ollivier-gooch-1997"></a>**Freitag and Ollivier-Gooch 1997**: L. A. Freitag and C. Ollivier-Gooch, *Tetrahedral mesh improvement using swapping and smoothing*, International Journal for Numerical Methods in Engineering 40(21), 3979–4002, 1997.
- <a id="frey-and-alauzet-2005"></a>**Frey and Alauzet 2005**: P. J. Frey and F. Alauzet, *Anisotropic mesh adaptation for CFD computations*, Computer Methods in Applied Mechanics and Engineering 194(48–49), 5068–5082, 2005. [doi:10.1016/j.cma.2004.11.025](https://doi.org/10.1016/j.cma.2004.11.025).
- <a id="frey-and-george-2008"></a>**Frey and George 2008**: P. J. Frey and P. L. George, *Mesh Generation: Application to Finite Elements*, 2nd edition, ISTE/Wiley, 2008.

## G

- <a id="galil-1986"></a>**Galil 1986**: Z. Galil, *Efficient algorithms for finding maximum matching in graphs*, ACM Computing Surveys 18(1), 23–38, 1986. [doi:10.1145/6462.6502](https://doi.org/10.1145/6462.6502).
- <a id="garanzha-et-al-2021"></a>**Garanzha et al. 2021**: V. Garanzha, I. Kaporin, L. Kudryavtseva, F. Protais, N. Ray and D. Sokolov, *Foldover-free maps in 50 lines of code*, ACM Transactions on Graphics 40(4), 102, 2021. [arXiv:2102.03069](https://arxiv.org/abs/2102.03069).
- <a id="garimella-and-shephard-2000"></a>**Garimella and Shephard 2000**: R. V. Garimella and M. S. Shephard, *Boundary layer mesh generation for viscous flow simulations*, International Journal for Numerical Methods in Engineering 49(1–2), 193–218, 2000.
- <a id="george-et-al-1991"></a>**George et al. 1991**: P. L. George, F. Hecht and E. Saltel, *Automatic mesh generator with specified boundary*, Computer Methods in Applied Mechanics and Engineering 92(3), 269–288, 1991. [doi:10.1016/0045-7825(91)90017-Z](https://doi.org/10.1016/0045-7825%2891%2990017-Z).
- <a id="george-et-al-2003"></a>**George et al. 2003**: P. L. George, H. Borouchaki and E. Saltel, *'Ultimate' robustness in meshing an arbitrary polyhedron*, International Journal for Numerical Methods in Engineering 58(7), 1061–1089, 2003. [doi:10.1002/nme.808](https://doi.org/10.1002/nme.808).
- <a id="geuzaine-and-remacle-2009"></a>**Geuzaine and Remacle 2009**: C. Geuzaine and J.-F. Remacle, *Gmsh: a 3-D finite element mesh generator with built-in pre- and post-processing facilities*, International Journal for Numerical Methods in Engineering 79(11), 1309–1331, 2009. [doi:10.1002/nme.2579](https://doi.org/10.1002/nme.2579).
- <a id="giannelli-et-al-2012"></a>**Giannelli et al. 2012**: C. Giannelli, B. Jüttler and H. Speleers, *THB-splines: the truncated basis for hierarchical splines*, Computer Aided Geometric Design 29(7), 485–498, 2012. [doi:10.1016/j.cagd.2012.03.025](https://doi.org/10.1016/j.cagd.2012.03.025).
- <a id="guigue-and-devillers-2003"></a>**Guigue and Devillers 2003**: P. Guigue and O. Devillers, *Fast and robust triangle-triangle overlap test using orientation predicates*, Journal of Graphics Tools 8(1), 25–32, 2003. [doi:10.1080/10867651.2003.10487579](https://doi.org/10.1080/10867651.2003.10487579).

## H

- <a id="halko-et-al-2011"></a>**Halko et al. 2011**: N. Halko, P.-G. Martinsson and J. A. Tropp, *Finding structure with randomness: probabilistic algorithms for constructing approximate matrix decompositions*, SIAM Review 53(2), 217–288, 2011. [doi:10.1137/090771806](https://doi.org/10.1137/090771806).
- <a id="hobby-1999"></a>**Hobby 1999**: J. D. Hobby, *Practical segment intersection with finite precision output*, Computational Geometry 13(4), 199–214, 1999. [doi:10.1016/S0925-7721(99)00021-8](https://doi.org/10.1016/S0925-7721%2899%2900021-8).
- <a id="hoppe-et-al-1992"></a>**Hoppe et al. 1992**: H. Hoppe, T. DeRose, T. Duchamp, J. McDonald and W. Stuetzle, *Surface reconstruction from unorganized points*, SIGGRAPH 1992, 71–78, 1992. [doi:10.1145/142920.134011](https://doi.org/10.1145/142920.134011).
- <a id="hoppe-et-al-1994"></a>**Hoppe et al. 1994**: H. Hoppe, T. DeRose, T. Duchamp, M. Halstead, H. Jin, J. McDonald, J. Schweitzer and W. Stuetzle, *Piecewise smooth surface reconstruction*, SIGGRAPH 1994, 295–302, 1994. [doi:10.1145/192161.192233](https://doi.org/10.1145/192161.192233).
- <a id="hu-et-al-2017"></a>**Hu et al. 2017**: K. Hu, D.-M. Yan, D. Bommes, P. Alliez and B. Benes, *Error-bounded and feature preserving surface remeshing with minimal angle improvement*, IEEE Transactions on Visualization and Computer Graphics 23(12), 2560–2573, 2017. [doi:10.1109/TVCG.2016.2632720](https://doi.org/10.1109/TVCG.2016.2632720).
- <a id="hu-et-al-2018"></a>**Hu et al. 2018**: Y. Hu, Q. Zhou, X. Gao, A. Jacobson, D. Zorin and D. Panozzo, *Tetrahedral meshing in the wild*, ACM Transactions on Graphics 37(4), 60, 2018. [doi:10.1145/3197517.3201353](https://doi.org/10.1145/3197517.3201353).
- <a id="hu-et-al-2020"></a>**Hu et al. 2020**: Y. Hu, T. Schneider, B. Wang, D. Zorin and D. Panozzo, *Fast tetrahedral meshing in the wild*, ACM Transactions on Graphics 39(4), 117, 2020. [doi:10.1145/3386569.3392385](https://doi.org/10.1145/3386569.3392385).
- <a id="huang-et-al-2018"></a>**Huang et al. 2018**: J. Huang, Y. Zhou, M. Nießner, J. R. Shewchuk and L. J. Guibas, *QuadriFlow: a scalable and robust method for quadrangulation*, Computer Graphics Forum 37(5), 147–160, 2018. [doi:10.1111/cgf.13498](https://doi.org/10.1111/cgf.13498).
- <a id="huang-et-al-2020"></a>**Huang et al. 2020**: J. Huang, Y. Zhou and L. Guibas, *ManifoldPlus: a robust and scalable watertight manifold surface generation method for triangle soups*, 2020. [arXiv:2005.11621](https://arxiv.org/abs/2005.11621).
- <a id="hunt-et-al-1988"></a>**Hunt et al. 1988**: J. C. R. Hunt, A. A. Wray and P. Moin, *Eddies, streams, and convergence zones in turbulent flows*, Center for Turbulence Research, Proceedings of the 1988 Summer Program, 193–208, 1988.

## J

- <a id="jacobson-et-al-2013"></a>**Jacobson et al. 2013**: A. Jacobson, L. Kavan and O. Sorkine-Hornung, *Robust inside-outside segmentation using generalized winding numbers*, ACM Transactions on Graphics 32(4), 33, 2013. [doi:10.1145/2461912.2461916](https://doi.org/10.1145/2461912.2461916).
- <a id="jakob-et-al-2015"></a>**Jakob et al. 2015**: W. Jakob, M. Tarini, D. Panozzo and O. Sorkine-Hornung, *Instant field-aligned meshes*, ACM Transactions on Graphics 34(6), 189, 2015. [doi:10.1145/2816795.2818078](https://doi.org/10.1145/2816795.2818078).
- <a id="jeong-and-hussain-1995"></a>**Jeong and Hussain 1995**: J. Jeong and F. Hussain, *On the identification of a vortex*, Journal of Fluid Mechanics 285, 69–94, 1995. [doi:10.1017/S0022112095000462](https://doi.org/10.1017/S0022112095000462).
- <a id="jiang-et-al-2022"></a>**Jiang et al. 2022**: Z. Jiang, J. Dai, Y. Hu, Y. Zhou, J. Dumas, Q. Zhou, G. S. Bajwa, D. Zorin, D. Panozzo and T. Schneider, *Declarative specification for unstructured mesh editing algorithms*, ACM Transactions on Graphics 41(6), 251, 2022. [doi:10.1145/3550454.3555513](https://doi.org/10.1145/3550454.3555513).
- <a id="johnen-et-al-2013"></a>**Johnen et al. 2013**: A. Johnen, J.-F. Remacle and C. Geuzaine, *Geometrical validity of curvilinear finite elements*, Journal of Computational Physics 233, 359–372, 2013.
- <a id="jovanovic-et-al-2014"></a>**Jovanović et al. 2014**: M. R. Jovanović, P. J. Schmid and J. W. Nichols, *Sparsity-promoting dynamic mode decomposition*, Physics of Fluids 26(2), 024103, 2014. [doi:10.1063/1.4863670](https://doi.org/10.1063/1.4863670).
- <a id="ju-et-al-2002"></a>**Ju et al. 2002**: T. Ju, F. Losasso, S. Schaefer and J. Warren, *Dual contouring of Hermite data*, ACM Transactions on Graphics 21(3), 339–346, 2002. [doi:10.1145/566654.566586](https://doi.org/10.1145/566654.566586).
- <a id="ju-et-al-2005"></a>**Ju et al. 2005**: T. Ju, S. Schaefer and J. Warren, *Mean value coordinates for closed triangular meshes*, ACM Transactions on Graphics 24(3), 561–566, 2005. [doi:10.1145/1073204.1073229](https://doi.org/10.1145/1073204.1073229).

## K

- <a id="kettner-et-al-2008"></a>**Kettner et al. 2008**: L. Kettner, K. Mehlhorn, S. Pion, S. Schirra and C. Yap, *Classroom examples of robustness problems in geometric computations*, Computational Geometry 40(1), 61–78, 2008. [doi:10.1016/j.comgeo.2007.06.003](https://doi.org/10.1016/j.comgeo.2007.06.003).
- <a id="klingner-2008"></a>**Klingner 2008**: B. M. Klingner, *Improving Tetrahedral Meshes*, PhD thesis, University of California, Berkeley, UCB/EECS-2008-145, 2008.
- <a id="klingner-and-shewchuk-2007"></a>**Klingner and Shewchuk 2007**: B. M. Klingner and J. R. Shewchuk, *Aggressive tetrahedral mesh improvement*, 16th International Meshing Roundtable, 3–23, 2007. [doi:10.1007/978-3-540-75103-8_1](https://doi.org/10.1007/978-3-540-75103-8_1).
- <a id="knoppel-et-al-2013"></a>**Knöppel et al. 2013**: F. Knöppel, K. Crane, U. Pinkall and P. Schröder, *Globally optimal direction fields*, ACM Transactions on Graphics 32(4), 59, 2013. [doi:10.1145/2461912.2462005](https://doi.org/10.1145/2461912.2462005).
- <a id="knupp-2001"></a>**Knupp 2001**: P. M. Knupp, *Algebraic mesh quality metrics*, SIAM Journal on Scientific Computing 23(1), 193–218, 2001. [doi:10.1137/S1064827500371499](https://doi.org/10.1137/S1064827500371499).
- <a id="kobbelt-et-al-2001"></a>**Kobbelt et al. 2001**: L. P. Kobbelt, M. Botsch, U. Schwanecke and H.-P. Seidel, *Feature sensitive surface extraction from volume data*, SIGGRAPH 2001, 57–66, 2001. [doi:10.1145/383259.383265](https://doi.org/10.1145/383259.383265).
- <a id="koch-et-al-2019"></a>**Koch et al. 2019**: S. Koch, A. Matveev, Z. Jiang, F. Williams, A. Artemov, E. Burnaev, M. Alexa, D. Zorin and D. Panozzo, *ABC: a big CAD model dataset for geometric deep learning*, IEEE/CVF Conference on Computer Vision and Pattern Recognition, 9601–9611, 2019. [arXiv:1812.06216](https://arxiv.org/abs/1812.06216).

## L

- <a id="labelle-and-shewchuk-2007"></a>**Labelle and Shewchuk 2007**: F. Labelle and J. R. Shewchuk, *Isosurface stuffing: fast tetrahedral meshes with good dihedral angles*, ACM Transactions on Graphics 26(3), 57, 2007. [doi:10.1145/1276377.1276448](https://doi.org/10.1145/1276377.1276448).
- <a id="lawson-1977"></a>**Lawson 1977**: C. L. Lawson, *Software for C1 surface interpolation*, Mathematical Software III, 161–194, 1977.
- <a id="lee-and-lo-1994"></a>**Lee and Lo 1994**: C. K. Lee and S. H. Lo, *A new scheme for the generation of a graded quadrilateral mesh*, Computers & Structures 52(5), 847–857, 1994. [doi:10.1016/0045-7949(94)90070-1](https://doi.org/10.1016/0045-7949%2894%2990070-1).
- <a id="levy-et-al-2002"></a>**Lévy et al. 2002**: B. Lévy, S. Petitjean, N. Ray and J. Maillot, *Least squares conformal maps for automatic texture atlas generation*, ACM Transactions on Graphics 21(3), 362–371, 2002. [doi:10.1145/566654.566590](https://doi.org/10.1145/566654.566590).
- <a id="li-et-al-2012"></a>**Li et al. 2012**: X. Li, J. Zheng, T. W. Sederberg, T. J. R. Hughes and M. A. Scott, *On linear independence of T-spline blending functions*, Computer Aided Geometric Design 29(1), 63–76, 2012. [doi:10.1016/j.cagd.2011.08.005](https://doi.org/10.1016/j.cagd.2011.08.005).
- <a id="liepa-2003"></a>**Liepa 2003**: P. Liepa, *Filling holes in meshes*, Symposium on Geometry Processing 2003, 200–206, 2003. [doi:10.2312/SGP/SGP03/200-206](https://doi.org/10.2312/SGP/SGP03/200-206).
- <a id="lindstrom-2000"></a>**Lindstrom 2000**: P. Lindstrom, *Out-of-core simplification of large polygonal models*, SIGGRAPH 2000, 259–262, 2000.
- <a id="lipman-et-al-2008"></a>**Lipman et al. 2008**: Y. Lipman, D. Levin and D. Cohen-Or, *Green coordinates*, ACM Transactions on Graphics 27(3), 78, 2008.
- <a id="lo-1985"></a>**Lo 1985**: S. H. Lo, *A new mesh generation scheme for arbitrary planar domains*, International Journal for Numerical Methods in Engineering 21(8), 1403–1426, 1985. [doi:10.1002/nme.1620210805](https://doi.org/10.1002/nme.1620210805).
- <a id="lohner-and-parikh-1988"></a>**Löhner and Parikh 1988**: R. Löhner and P. Parikh, *Generation of three-dimensional unstructured grids by the advancing-front method*, International Journal for Numerical Methods in Fluids 8(10), 1135–1149, 1988. [doi:10.1002/fld.1650081003](https://doi.org/10.1002/fld.1650081003).
- <a id="loop-1987"></a>**Loop 1987**: C. Loop, *Smooth subdivision surfaces based on triangles*, Master's thesis, University of Utah, 1987.
- <a id="loop-and-schaefer-2008"></a>**Loop and Schaefer 2008**: C. Loop and S. Schaefer, *Approximating Catmull-Clark subdivision surfaces with bicubic patches*, ACM Transactions on Graphics 27(1), 8, 2008.
- <a id="loseille-and-alauzet-2011"></a>**Loseille and Alauzet 2011**: A. Loseille and F. Alauzet, *Continuous mesh framework part I: well-posed continuous interpolation error*, SIAM Journal on Numerical Analysis 49(1), 38–60, 2011. [doi:10.1137/090754078](https://doi.org/10.1137/090754078).
- <a id="low-2004"></a>**Low 2004**: K.-L. Low, *Linear least-squares optimization for point-to-plane ICP surface registration*, University of North Carolina at Chapel Hill, TR04-004, 2004.
- <a id="lukacs-et-al-1998"></a>**Lukács et al. 1998**: G. Lukács, R. Martin and D. Marshall, *Faithful least-squares fitting of spheres, cylinders, cones and tori for reliable segmentation*, 5th European Conference on Computer Vision, 671–686, 1998. [doi:10.1007/BFb0055697](https://doi.org/10.1007/BFb0055697).

## M

- <a id="ma-and-hewitt-2003"></a>**Ma and Hewitt 2003**: Y. L. Ma and W. T. Hewitt, *Point inversion and projection for NURBS curve and surface: control polygon approach*, Computer Aided Geometric Design 20(2), 79–99, 2003. [doi:10.1016/S0167-8396(03)00021-9](https://doi.org/10.1016/S0167-8396%2803%2900021-9).
- <a id="marot-and-remacle-2020"></a>**Marot and Remacle 2020**: C. Marot and J.-F. Remacle, *Quality tetrahedral mesh generation with HXT*, 2020. [arXiv:2008.08508](https://arxiv.org/abs/2008.08508).
- <a id="marot-et-al-2019"></a>**Marot et al. 2019**: C. Marot, J. Pellerin and J.-F. Remacle, *One machine, one minute, three billion tetrahedra*, International Journal for Numerical Methods in Engineering 117(9), 967–990, 2019. [doi:10.1002/nme.5987](https://doi.org/10.1002/nme.5987).
- <a id="miller-et-al-2003"></a>**Miller et al. 2003**: G. L. Miller, S. E. Pav and N. J. Walkington, *When and why Ruppert's algorithm works*, 12th International Meshing Roundtable, 91–102, 2003.
- <a id="mitchell-1997"></a>**Mitchell 1997**: S. A. Mitchell, *High fidelity interval assignment*, 6th International Meshing Roundtable, 33–44, 1997.
- <a id="mitchell-and-tautges-1995"></a>**Mitchell and Tautges 1995**: S. A. Mitchell and T. J. Tautges, *Pillowing doublets: refining a mesh to ensure that faces share at most one edge*, 4th International Meshing Roundtable, 231–240, 1995.
- <a id="moller-and-trumbore-1997"></a>**Möller and Trumbore 1997**: T. Möller and B. Trumbore, *Fast, minimum storage ray-triangle intersection*, Journal of Graphics Tools 2(1), 21–28, 1997. [doi:10.1080/10867651.1997.10487468](https://doi.org/10.1080/10867651.1997.10487468).
- <a id="moxey-et-al-2016"></a>**Moxey et al. 2016**: D. Moxey, D. Ekelschot, Ü. Keskin, S. J. Sherwin and J. Peiró, *High-order curvilinear meshing using a thermo-elastic analogy*, Computer-Aided Design 72, 130–139, 2016. [doi:10.1016/j.cad.2015.09.007](https://doi.org/10.1016/j.cad.2015.09.007).

## N

- <a id="nielson-2004"></a>**Nielson 2004**: G. M. Nielson, *Dual marching cubes*, IEEE Visualization 2004, 489–496, 2004. [doi:10.1109/VISUAL.2004.28](https://doi.org/10.1109/VISUAL.2004.28).

## O

- <a id="owen-1998"></a>**Owen 1998**: S. J. Owen, *A survey of unstructured mesh generation technology*, 7th International Meshing Roundtable, 239–267, 1998.
- <a id="owen-et-al-1999"></a>**Owen et al. 1999**: S. J. Owen, M. L. Staten, S. A. Canann and S. Saigal, *Q-Morph: an indirect approach to advancing front quad meshing*, International Journal for Numerical Methods in Engineering 44(9), 1317–1340, 1999.

## P

- <a id="pauly-et-al-2002"></a>**Pauly et al. 2002**: M. Pauly, M. Gross and L. P. Kobbelt, *Efficient simplification of point-sampled surfaces*, IEEE Visualization 2002, 163–170, 2002. [doi:10.1109/VISUAL.2002.1183771](https://doi.org/10.1109/VISUAL.2002.1183771).
- <a id="pav-and-walkington-2005"></a>**Pav and Walkington 2005**: S. E. Pav and N. J. Walkington, *Delaunay refinement by corner lopping*, 14th International Meshing Roundtable, 165–181, 2005.
- <a id="peraire-et-al-1987"></a>**Peraire et al. 1987**: J. Peraire, M. Vahdati, K. Morgan and O. C. Zienkiewicz, *Adaptive remeshing for compressible flow computations*, Journal of Computational Physics 72(2), 449–466, 1987. [doi:10.1016/0021-9991(87)90093-3](https://doi.org/10.1016/0021-9991%2887%2990093-3).
- <a id="persson-2006"></a>**Persson 2006**: P.-O. Persson, *Mesh size functions for implicit geometries and PDE-based gradient limiting*, Engineering with Computers 22, 95–109, 2006. [doi:10.1007/s00366-006-0014-1](https://doi.org/10.1007/s00366-006-0014-1).
- <a id="persson-and-peraire-2009"></a>**Persson and Peraire 2009**: P.-O. Persson and J. Peraire, *Curved mesh generation and mesh refinement using Lagrangian solid mechanics*, 47th AIAA Aerospace Sciences Meeting, AIAA 2009-949, 2009. [doi:10.2514/6.2009-949](https://doi.org/10.2514/6.2009-949).
- <a id="peters-2000"></a>**Peters 2000**: J. Peters, *Patching Catmull-Clark meshes*, SIGGRAPH 2000, 255–258, 2000.
- <a id="piegl-and-tiller-1997"></a>**Piegl and Tiller 1997**: L. Piegl and W. Tiller, *The NURBS Book*, 2nd edition, Springer, 1997. [doi:10.1007/978-3-642-59223-2](https://doi.org/10.1007/978-3-642-59223-2).
- <a id="pirzadeh-1996"></a>**Pirzadeh 1996**: S. Pirzadeh, *Three-dimensional unstructured viscous grids by the advancing-layers method*, AIAA Journal 34(1), 43–49, 1996. [doi:10.2514/3.13019](https://doi.org/10.2514/3.13019).

## R

- <a id="rebay-1993"></a>**Rebay 1993**: S. Rebay, *Efficient unstructured mesh generation by means of Delaunay triangulation and Bowyer–Watson algorithm*, Journal of Computational Physics 106(1), 125–138, 1993. [doi:10.1006/jcph.1993.1097](https://doi.org/10.1006/jcph.1993.1097).
- <a id="remacle-et-al-2010"></a>**Remacle et al. 2010**: J.-F. Remacle, C. Geuzaine, G. Compère and E. Marchandise, *High-quality surface remeshing using harmonic maps*, International Journal for Numerical Methods in Engineering 83(4), 403–425, 2010. [doi:10.1002/nme.2824](https://doi.org/10.1002/nme.2824).
- <a id="remacle-et-al-2012"></a>**Remacle et al. 2012**: J.-F. Remacle, J. Lambrechts, B. Seny, E. Marchandise, A. Johnen and C. Geuzaine, *Blossom-Quad: a non-uniform quadrilateral mesh generator using a minimum-cost perfect-matching algorithm*, International Journal for Numerical Methods in Engineering 89(9), 1102–1119, 2012. [doi:10.1002/nme.3279](https://doi.org/10.1002/nme.3279).
- <a id="remacle-et-al-2013"></a>**Remacle et al. 2013**: J.-F. Remacle, F. Henrotte, T. Carrier-Baudouin, E. Béchet, E. Marchandise, C. Geuzaine and T. Mouton, *A frontal Delaunay quad mesh generator using the L∞ norm*, International Journal for Numerical Methods in Engineering 94(5), 494–512, 2013. [doi:10.1002/nme.4458](https://doi.org/10.1002/nme.4458).
- <a id="rousseeuw-1984"></a>**Rousseeuw 1984**: P. J. Rousseeuw, *Least median of squares regression*, Journal of the American Statistical Association 79(388), 871–880, 1984. [doi:10.1080/01621459.1984.10477105](https://doi.org/10.1080/01621459.1984.10477105).
- <a id="ruppert-1995"></a>**Ruppert 1995**: J. Ruppert, *A Delaunay refinement algorithm for quality 2-dimensional mesh generation*, Journal of Algorithms 18(3), 548–585, 1995. [doi:10.1006/jagm.1995.1021](https://doi.org/10.1006/jagm.1995.1021).
- <a id="rusu-et-al-2008"></a>**Rusu et al. 2008**: R. B. Rusu, Z. C. Marton, N. Blodow, M. Dolha and M. Beetz, *Towards 3D point cloud based object maps for household environments*, Robotics and Autonomous Systems 56(11), 927–941, 2008. [doi:10.1016/j.robot.2008.08.005](https://doi.org/10.1016/j.robot.2008.08.005).

## S

- <a id="sander-et-al-2001"></a>**Sander et al. 2001**: P. V. Sander, J. Snyder, S. J. Gortler and H. Hoppe, *Texture mapping progressive meshes*, SIGGRAPH 2001, 409–416, 2001. [doi:10.1145/383259.383307](https://doi.org/10.1145/383259.383307).
- <a id="schnabel-et-al-2007"></a>**Schnabel et al. 2007**: R. Schnabel, R. Wahl and R. Klein, *Efficient RANSAC for point-cloud shape detection*, Computer Graphics Forum 26(2), 214–226, 2007. [doi:10.1111/j.1467-8659.2007.01016.x](https://doi.org/10.1111/j.1467-8659.2007.01016.x).
- <a id="schoberl-1997"></a>**Schöberl 1997**: J. Schöberl, *NETGEN: an advancing front 2D/3D-mesh generator based on abstract rules*, Computing and Visualization in Science 1, 41–52, 1997. [doi:10.1007/s007910050004](https://doi.org/10.1007/s007910050004).
- <a id="scott-et-al-2011"></a>**Scott et al. 2011**: M. A. Scott, M. J. Borden, C. V. Verhoosel, T. W. Sederberg and T. J. R. Hughes, *Isogeometric finite element data structures based on Bézier extraction of T-splines*, International Journal for Numerical Methods in Engineering 88(2), 126–156, 2011. [doi:10.1002/nme.3167](https://doi.org/10.1002/nme.3167).
- <a id="scott-et-al-2012"></a>**Scott et al. 2012**: M. A. Scott, X. Li, T. W. Sederberg and T. J. R. Hughes, *Local refinement of analysis-suitable T-splines*, Computer Methods in Applied Mechanics and Engineering 213–216, 206–222, 2012. [doi:10.1016/j.cma.2011.11.022](https://doi.org/10.1016/j.cma.2011.11.022).
- <a id="sharp-et-al-2019"></a>**Sharp et al. 2019**: N. Sharp, Y. Soliman and K. Crane, *Navigating intrinsic triangulations*, ACM Transactions on Graphics 38(4), 55, 2019. [doi:10.1145/3306346.3322979](https://doi.org/10.1145/3306346.3322979).
- <a id="sheffer-et-al-2000"></a>**Sheffer et al. 2000**: A. Sheffer, M. Bercovier, T. D. Blacker and J. Clements, *Virtual topology operators for meshing*, International Journal of Computational Geometry & Applications 10(3), 309–331, 2000.
- <a id="shepherd-and-johnson-2008"></a>**Shepherd and Johnson 2008**: J. F. Shepherd and C. R. Johnson, *Hexahedral mesh generation constraints*, Engineering with Computers 24, 195–213, 2008. [doi:10.1007/s00366-008-0091-4](https://doi.org/10.1007/s00366-008-0091-4).
- <a id="sherwin-and-peiro-2002"></a>**Sherwin and Peiró 2002**: S. J. Sherwin and J. Peiró, *Mesh generation in curvilinear domains using high-order elements*, International Journal for Numerical Methods in Engineering 53(1), 207–223, 2002.
- <a id="shewchuk-1997"></a>**Shewchuk 1997**: J. R. Shewchuk, *Adaptive precision floating-point arithmetic and fast robust geometric predicates*, Discrete & Computational Geometry 18, 305–363, 1997. [doi:10.1007/PL00009321](https://doi.org/10.1007/PL00009321).
- <a id="shewchuk-1997b"></a>**Shewchuk 1997b**: J. R. Shewchuk, *Delaunay Refinement Mesh Generation*, PhD thesis, Carnegie Mellon University, CMU-CS-97-137, 1997.
- <a id="shewchuk-2002"></a>**Shewchuk 2002**: J. R. Shewchuk, *Delaunay refinement algorithms for triangular mesh generation*, Computational Geometry 22(1–3), 21–74, 2002.
- <a id="shewchuk-2002b"></a>**Shewchuk 2002b**: J. R. Shewchuk, *What is a good linear element? Interpolation, conditioning, and quality measures*, 11th International Meshing Roundtable, 115–126, 2002.
- <a id="shewchuk-2002c"></a>**Shewchuk 2002c**: J. R. Shewchuk, *Two discrete optimization algorithms for the topological improvement of tetrahedral meshes*, unpublished manuscript, 2002.
- <a id="shewchuk-2008"></a>**Shewchuk 2008**: J. R. Shewchuk, *General-dimensional constrained Delaunay and constrained regular triangulations, I: combinatorial properties*, Discrete & Computational Geometry 39, 580–637, 2008. [doi:10.1007/s00454-008-9060-3](https://doi.org/10.1007/s00454-008-9060-3).
- <a id="shunmugam-1986"></a>**Shunmugam 1986**: M. S. Shunmugam, *On assessment of geometric errors*, International Journal of Production Research 24(2), 413–425, 1986. [doi:10.1080/00207548608919738](https://doi.org/10.1080/00207548608919738).
- <a id="si-2015"></a>**Si 2015**: H. Si, *TetGen, a Delaunay-based quality tetrahedral mesh generator*, ACM Transactions on Mathematical Software 41(2), 11, 2015. [doi:10.1145/2629697](https://doi.org/10.1145/2629697).
- <a id="si-and-gartner-2005"></a>**Si and Gärtner 2005**: H. Si and K. Gärtner, *Meshing piecewise linear complexes by constrained Delaunay tetrahedralizations*, 14th International Meshing Roundtable, 147–163, 2005. [doi:10.1007/3-540-29090-7_9](https://doi.org/10.1007/3-540-29090-7_9).
- <a id="sieger-et-al-2010"></a>**Sieger et al. 2010**: D. Sieger, P. Alliez and M. Botsch, *Optimizing Voronoi diagrams for polygonal finite element computations*, 19th International Meshing Roundtable, 335–350, 2010. [doi:10.1007/978-3-642-15414-0_20](https://doi.org/10.1007/978-3-642-15414-0_20).
- <a id="sirovich-1987"></a>**Sirovich 1987**: L. Sirovich, *Turbulence and the dynamics of coherent structures. Part I: coherent structures*, Quarterly of Applied Mathematics 45(3), 561–571, 1987. [doi:10.1090/qam/910462](https://doi.org/10.1090/qam/910462).
- <a id="sorkine-and-alexa-2007"></a>**Sorkine and Alexa 2007**: O. Sorkine and M. Alexa, *As-rigid-as-possible surface modeling*, Symposium on Geometry Processing 2007, 109–116, 2007. [doi:10.2312/SGP/SGP07/109-116](https://doi.org/10.2312/SGP/SGP07/109-116).
- <a id="staten-et-al-1999"></a>**Staten et al. 1999**: M. L. Staten, S. A. Canann and S. J. Owen, *BMSweep: locating interior nodes during sweeping*, Engineering with Computers 15, 212–218, 1999. [doi:10.1007/s003660050016](https://doi.org/10.1007/s003660050016).
- <a id="stein-et-al-2003"></a>**Stein et al. 2003**: K. Stein, T. Tezduyar and R. Benney, *Mesh moving techniques for fluid-structure interactions with large displacements*, Journal of Applied Mechanics 70(1), 58–63, 2003. [doi:10.1115/1.1530635](https://doi.org/10.1115/1.1530635).

## T

- <a id="teschemacher-et-al-2018"></a>**Teschemacher et al. 2018**: T. Teschemacher, A. M. Bauer, T. Oberbichler, M. Breitenberger, R. Rossi, R. Wüchner and K.-U. Bletzinger, *Realization of CAD-integrated shell simulation based on isogeometric B-Rep analysis*, Advanced Modeling and Simulation in Engineering Sciences 5, 19, 2018. [doi:10.1186/s40323-018-0109-4](https://doi.org/10.1186/s40323-018-0109-4).
- <a id="tezduyar-et-al-1992"></a>**Tezduyar et al. 1992**: T. E. Tezduyar, M. Behr, S. Mittal and A. A. Johnson, *Computation of unsteady incompressible flows with the stabilized finite element methods: space-time formulations, iterative strategies and massively parallel implementations*, New Methods in Transient Analysis, ASME PVP 246, 7–24, 1992.
- <a id="toulorge-et-al-2013"></a>**Toulorge et al. 2013**: T. Toulorge, C. Geuzaine, J.-F. Remacle and J. Lambrechts, *Robust untangling of curvilinear meshes*, Journal of Computational Physics 254, 8–26, 2013. [doi:10.1016/j.jcp.2013.07.022](https://doi.org/10.1016/j.jcp.2013.07.022).
- <a id="toulorge-et-al-2016"></a>**Toulorge et al. 2016**: T. Toulorge, J. Lambrechts and J.-F. Remacle, *Optimizing the geometrical accuracy of curvilinear meshes*, Journal of Computational Physics 310, 361–380, 2016. [doi:10.1016/j.jcp.2016.01.023](https://doi.org/10.1016/j.jcp.2016.01.023), [arXiv:1507.04052](https://arxiv.org/abs/1507.04052).
- <a id="tristano-et-al-1998"></a>**Tristano et al. 1998**: J. R. Tristano, S. J. Owen and S. A. Canann, *Advancing front surface mesh generation in parametric space using a Riemannian surface definition*, 7th International Meshing Roundtable, 429–445, 1998.
- <a id="tu-et-al-2014"></a>**Tu et al. 2014**: J. H. Tu, C. W. Rowley, D. M. Luchtenburg, S. L. Brunton and J. N. Kutz, *On dynamic mode decomposition: theory and applications*, Journal of Computational Dynamics 1(2), 391–421, 2014. [doi:10.3934/jcd.2014.1.391](https://doi.org/10.3934/jcd.2014.1.391).

## U

- <a id="ungor-2009"></a>**Üngör 2009**: A. Üngör, *Off-centers: a new type of Steiner points for computing size-optimal quality-guaranteed Delaunay triangulations*, Computational Geometry 42(2), 109–118, 2009. [doi:10.1016/j.comgeo.2008.06.002](https://doi.org/10.1016/j.comgeo.2008.06.002).

## V

- <a id="valette-et-al-2008"></a>**Valette et al. 2008**: S. Valette, J.-M. Chassery and R. Prost, *Generic remeshing of 3D triangular meshes with metric-dependent discrete Voronoi diagrams*, IEEE Transactions on Visualization and Computer Graphics 14(2), 369–381, 2008. [doi:10.1109/TVCG.2007.70430](https://doi.org/10.1109/TVCG.2007.70430).
- <a id="van-oosterom-and-strackee-1983"></a>**Van Oosterom and Strackee 1983**: A. Van Oosterom and J. Strackee, *The solid angle of a plane triangle*, IEEE Transactions on Biomedical Engineering BME-30(2), 125–126, 1983. [doi:10.1109/TBME.1983.325207](https://doi.org/10.1109/TBME.1983.325207).

## W

- <a id="wang-et-al-2006"></a>**Wang et al. 2006**: W. Wang, H. Pottmann and Y. Liu, *Fitting B-spline curves to point clouds by curvature-based squared distance minimization*, ACM Transactions on Graphics 25(2), 214–238, 2006. [doi:10.1145/1138450.1138453](https://doi.org/10.1145/1138450.1138453).
- <a id="watson-1981"></a>**Watson 1981**: D. F. Watson, *Computing the n-dimensional Delaunay tessellation with application to Voronoi polytopes*, The Computer Journal 24(2), 167–172, 1981. [doi:10.1093/comjnl/24.2.167](https://doi.org/10.1093/comjnl/24.2.167).
- <a id="willis-et-al-2021"></a>**Willis et al. 2021**: K. D. D. Willis, Y. Pu, J. Luo, H. Chu, T. Du, J. G. Lambourne, A. Solar-Lezama and W. Matusik, *Fusion 360 Gallery: a dataset and environment for programmatic CAD construction from human design sequences*, ACM Transactions on Graphics 40(4), 54, 2021. [doi:10.1145/3450626.3459818](https://doi.org/10.1145/3450626.3459818).
- <a id="wu-and-kobbelt-2005"></a>**Wu and Kobbelt 2005**: J. Wu and L. Kobbelt, *Structure recovery via hybrid variational surface approximation*, Computer Graphics Forum 24(3), 277–284, 2005. [doi:10.1111/j.1467-8659.2005.00852.x](https://doi.org/10.1111/j.1467-8659.2005.00852.x).

## Y

- <a id="yan-et-al-2013"></a>**Yan et al. 2013**: D.-M. Yan, W. Wang, B. Lévy and Y. Liu, *Efficient computation of clipped Voronoi diagram for mesh generation*, Computer-Aided Design 45(4), 843–852, 2013. [doi:10.1016/j.cad.2011.09.004](https://doi.org/10.1016/j.cad.2011.09.004).

## Z

- <a id="zhang-and-naga-2005"></a>**Zhang and Naga 2005**: Z. Zhang and A. Naga, *A new finite element gradient recovery method: superconvergence property*, SIAM Journal on Scientific Computing 26(4), 1192–1213, 2005. [doi:10.1137/s1064827503402837](https://doi.org/10.1137/s1064827503402837).
- <a id="zhou-and-jacobson-2016"></a>**Zhou and Jacobson 2016**: Q. Zhou and A. Jacobson, *Thingi10K: a dataset of 10,000 3D-printing models*, 2016. [arXiv:1605.04797](https://arxiv.org/abs/1605.04797).
- <a id="zhou-et-al-2016"></a>**Zhou et al. 2016**: Q. Zhou, E. Grinspun, D. Zorin and A. Jacobson, *Mesh arrangements for solid geometry*, ACM Transactions on Graphics 35(4), 39, 2016. [doi:10.1145/2897824.2925901](https://doi.org/10.1145/2897824.2925901).
- <a id="zienkiewicz-and-zhu-1987"></a>**Zienkiewicz and Zhu 1987**: O. C. Zienkiewicz and J. Z. Zhu, *A simple error estimator and adaptive procedure for practical engineering analysis*, International Journal for Numerical Methods in Engineering 24(2), 337–357, 1987. [doi:10.1002/nme.1620240206](https://doi.org/10.1002/nme.1620240206).
- <a id="zienkiewicz-and-zhu-1992"></a>**Zienkiewicz and Zhu 1992**: O. C. Zienkiewicz and J. Z. Zhu, *The superconvergent patch recovery and a posteriori error estimates. Part 1: the recovery technique*, International Journal for Numerical Methods in Engineering 33(7), 1331–1364, 1992. [doi:10.1002/nme.1620330702](https://doi.org/10.1002/nme.1620330702).
