# DOI re-check against Crossref (and DataCite)

Checked 2026-11-01 against `api.crossref.org/works` (and `api.datacite.org/dois` for Zenodo). Bibliography: `/home/claude/datacentre-cooling-cfd/paper/references.bib` (not edited).
Comparison: title (case, punctuation and LaTeX braces ignored), first author's family name, year, journal or container.

| key | DOI | Crossref title | first author | year | match |
|---|---|---|---|---|---|
| ghia1982 | 10.1016/0021-9991(82)90058-4 | High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method | Ghia | 1982 | OK |
| devahldavis1983 | 10.1002/fld.1650030305 | Natural convection of air in a square cavity: A bench mark numerical solution | De Vahl Davis | 1983 | OK |
| armaly1983 | 10.1017/S0022112083002839 | Experimental and theoretical investigation of backward-facing step flow | Armaly | 1983 | OK |
| driver1985 | 10.2514/3.8890 | Features of a reattaching turbulent shear layer in divergent channelflow | Driver | 1985 | OK (Crossref title has the typo "channelflow"; the bib's "channel flow" is right) |
| ampofo2003 | 10.1016/S0017-9310(03)00147-9 | Experimental benchmark data for turbulent natural convection in an air filled square cavity | Ampofo | 2003 | OK |
| gutmark1976 | 10.1017/S0022112076001468 | The planar turbulent jet | Gutmark | 1976 | OK |
| launder1974 | 10.1016/0045-7825(74)90029-2 | The numerical computation of turbulent flows | Launder | 1974 | OK |
| menter1994 | 10.2514/3.12149 | Two-equation eddy-viscosity turbulence models for engineering applications | Menter | 1994 | OK |
| shih1995 | 10.1016/0045-7930(94)00032-T | A new k-ϵ eddy viscosity model for high reynolds number turbulent flows | Shih | 1995 | OK |
| weller1998 | 10.1063/1.168744 | A tensorial approach to computational continuum mechanics using object-oriented techniques | Weller | 1998 | OK |
| gray1976 | 10.1016/0017-9310(76)90168-X | The validity of the boussinesq approximation for liquids and gases | Gray | 1976 | OK |
| roache1994 | 10.1115/1.2910291 | Perspective: A Method for Uniform Reporting of Grid Refinement Studies | Roache | 1994 | OK |
| celik2008 | 10.1115/1.2960953 | Procedure for Estimation and Reporting of Uncertainty Due to Discretization in CFD Applications | (none in Crossref) | 2008 | OK for title, year, journal, vol 130(7), 078001. Crossref has NO author list, so the author list cannot be checked here (see Problems) |
| sharma2002 | 10.2514/6.2002-3091 | Dimensionless Parameters for Evaluation of Thermal Design and Performance of Large-scale Data Centers | Sharma | 2002 | OK (authors Sharma, Bash, Patel match; container 8th AIAA/ASME Joint Thermophysics and Heat Transfer Conference) |
| patankar2010 | 10.1115/1.4000703 | Airflow and Cooling in a Data Center | Patankar | 2010 | OK |
| chu2019 | 10.1016/j.apenergy.2019.02.041 | A review on airflow management in data centers | Chu | 2019 | OK |
| fulpagare2015 | 10.1016/j.rser.2014.11.056 | Advances in data center thermal management | Fulpagare | 2015 | OK |
| khalaj2017 | 10.1016/j.apenergy.2017.08.037 | A Review on efficient thermal management of air- and liquid-cooled data centers: From chip to the cooling system | Habibi Khalaj | 2017 | MISMATCH (author name form): Crossref gives given name "Ali", family name "Habibi Khalaj"; bib has `Khalaj, A. H.`. Title, year, journal, pages match |
| alkharabsheh2015 | 10.1115/1.4031326 | A Brief Overview of Recent Developments in Thermal Management in Data Centers | Alkharabsheh | 2015 | MISMATCH (author list): Crossref lists 8 authors, with Kanad Ghose 5th (between Agonafer and Ortega); bib has 7 and leaves out Ghose. Title, year, journal, 137(4) 040801 match |
| karki2006 | 10.1016/j.buildenv.2005.03.005 | Airflow distribution through perforated tiles in raised-floor data centers | Karki | 2006 | OK |
| arghode2013 | 10.1109/TCPMT.2013.2251058 | Modeling Strategies for Air Flow Through Perforated Tiles in a Data Center | Arghode | 2013 | OK (3(5), 800-810 also match) |
| abdelmaksoud2010 | 10.1109/ITHERM.2010.5501413 | Experimental and computational study of perforated floor tile in data centers | Abdelmaksoud | 2010 | OK (6 authors and pp. 1-10 match) |
| fakhim2011 | 10.1016/j.applthermaleng.2011.03.025 | Cooling solutions in an operational data centre: A case study | Fakhim | 2011 | OK |
| nada2016ijr | 10.1016/j.ijrefrig.2015.10.027 | Experimental investigations of air conditioning solutions in high power density data centers using a scaled physical model | Nada | 2016 | OK |
| nada2016aej | 10.1016/j.aej.2016.02.025 | CFD investigations of data centers' thermal performance for different configurations of CRACs units and aisles separation | Nada | 2016 | OK |
| wibron2018 | 10.3390/en11030644 | Computational Fluid Dynamics Modeling and Validating Experiments of Airflow in a Data Center | Wibron | 2018 | OK |
| wibron2019 | 10.3390/en12081473 | Comparing Performance Metrics of Partial Aisle Containments in Hard Floor and Raised Floor Data Centers Using CFD | Wibron | 2019 | OK |
| samadiani2010 | 10.1108/09615531011048231 | Reduced order thermal modeling of data centers via proper orthogonal decomposition: a review | Samadiani | 2010 | OK |
| athavale2019 | 10.1016/j.ijheatmasstransfer.2019.02.041 | Comparison of data driven modeling approaches for temperature prediction in data centers | Athavale | 2019 | OK |
| erden2014 | 10.1080/10789669.2014.930280 | A hybrid lumped capacitance-CFD model for the simulation of data center transients | Erden | 2014 | OK |
| alkharabsheh2012 | 10.1115/IMECE2012-89681 | Transient Analysis for Contained-Cold-Aisle Data Center | Alkharabsheh | 2012 | OK (print 2012-11-09, online 2013-10-08, a 1-year difference; bib 2012 = print. Container "Volume 9: Micro- and Nano-Systems Engineering and Packaging, Parts A and B", pp. 1167-1174) |
| guo2025 | 10.1016/j.buildenv.2025.112675 | FNM-based rack model and CFD-FNM coupling framework for data center rack-level simulation | Guo | 2025 | OK |
| barestrand2023 | 10.51560/ofj.v3.59 | Modeling Convective Heat Transfer of Air in a Data Center Using OpenFOAM: Evaluation of the Boussinesq Buoyancy Approximation | Barestrand | 2023 | OK (vol 3, pp. 146-158 match) |
| choi2022 | 10.1016/j.buildenv.2021.108704 | Development of an adaptive artificial neural network model and optimal control algorithm for a data center cyber–physical system | Choi | 2022 | OK |
| pope2000 | 10.1017/CBO9780511840531 | Turbulent Flows | Pope | 2000 | OK (monograph, Cambridge University Press; print 2000, online 2012, bib uses print year) |
| henkes1991 | 10.1016/0017-9310(91)90258-G | Natural-convection flow in a square cavity calculated with low-Reynolds-number turbulence models | Henkes | 1991 | OK (34(2), 377-388 match) |
| spalding1961 | 10.1115/1.3641728 | A Single Formula for the "Law of the Wall" | Spalding | 1961 | OK (28(3), 455-458 match) |
| kuzay2022 | 10.1016/j.dib.2022.108587 | Numerical and experimental dataset for a retrofitted data center | Kuzay | 2022 | OK |
| kuzay2022data | 10.5281/zenodo.7035829 | (DataCite) Numerical and experimental dataset for an air-cooled data center | Kuzay | 2022 | OK (DataCite, publisher Zenodo, type Dataset, 8 creators match. DataCite `version` is null; the bib says "version 2", which is not confirmed by DataCite) |
| kuzay2022retro | 10.1016/j.csite.2022.102228 | Retrofitting of an air-cooled data center for energy efficiency | Kuzay | 2022 | OK |
| tang2006 | 10.1109/ICISIP.2006.4286097 | Sensor-Based Fast Thermal Evaluation Model For Energy Efficient High-Performance Datacenters | Tang | 2006 | OK |
| sobol2001 | 10.1016/S0378-4754(00)00270-6 | Global sensitivity indices for nonlinear mathematical models and their Monte Carlo estimates | Sobol′ | 2001 | OK |
| saltelli2010 | 10.1016/j.cpc.2009.09.018 | Variance based sensitivity analysis of model output. Design and estimator for the total sensitivity index | Saltelli | 2010 | OK |
| ishigami1990 | 10.1109/ISUMA.1990.151285 | An importance quantification technique in uncertainty analysis for computer models | Ishigami | (null; "[1990]" in container) | OK (Crossref `issued` date is null; container "[1990] Proceedings. First International Symposium on Uncertainty Modeling and Analysis" gives 1990) |

**Totals: 42 OK, 2 MISMATCH (khalaj2017, alkharabsheh2015), 0 NOT FOUND.** All 44 DOIs resolve to the intended work.

## Missing DOIs found

Crossref title searches (`query.bibliographic`, rows=3) for the 7 entries without a DOI:

| key | result |
|---|---|
| schmidt2005 | **DOI found: 10.1147/rd.494.0709.** Crossref: "Challenges of data center thermal management", R. R. Schmidt, E. E. Cruz, M. Iyengar, IBM Journal of Research and Development, 2005, vol. 49, issue 4.5, pp. **709-723**. Title, all three authors, year and journal match. Note that Crossref gives end page 723; the bib (and its comment) give 722. |
| herrlin2005 | No match. Top hits were other Herrlin papers (ITHERM 2006 10.1109/itherm.2006.1645375; INTELEC 2006 10.1109/intlec.2006.251602), not the ASHRAE Transactions RCI paper. No DOI. |
| herrlin2008 | No match. Top hit was Seymour & Herrlin, IPACK 2015 (10.1115/ipack2015-48400), a different paper. No DOI. |
| vangilder2007 | No match. Top hits were other VanGilder papers (IPACK2007-33447 "Partially Decoupled Aisle Method...", InterPACK2009-89161, IPACK2011-52138). No DOI for the ASHRAE Transactions Capture Index paper. |
| versteeg2007 | No match. Top hits were unrelated FVM chapters (Kitamura 2020; Sharma 2016/2021). No DOI for the Pearson textbook (normal for this book; the ISBN is enough). |
| ashrae2021thermal | No match. Top hit was Ellsworth, "New ASHRAE Thermal Guidelines for Air and Liquid Cooling", SC Companion 2012 (10.1109/sc.companion.2012.122), a different work. No DOI. |
| nasatmr_bfs | No match (web page; top hits were unrelated backward-facing-step papers). No DOI expected. |

So one missing DOI was found: **schmidt2005 → 10.1147/rd.494.0709**.

## Problems

1. **alkharabsheh2015 (10.1115/1.4031326): author list conflicts with Crossref.** Crossref (deposited by ASME) lists 8 authors in this order: Sami Alkharabsheh, John Fernandes, Betsegaw Gebrehiwot, Dereje Agonafer, **Kanad Ghose**, Alfonso Ortega, Yogendra Joshi, Bahgat Sammakia. The bib has 7 and leaves out Ghose. The bib comment and `reference_check_log.md` say "Ghose is not an author", based on the ASME Digital Collection page. That earlier correction looks wrong. Check the ASME landing page or PDF and most likely restore Ghose as 5th author.
2. **khalaj2017 (10.1016/j.apenergy.2017.08.037): first author's name form.** Crossref gives given name "Ali", family name "Habibi Khalaj". The bib has `Khalaj, A. H.`, which prints as "A. H. Khalaj". It should be `{Habibi Khalaj}, A.`; the braces keep the two-part surname together.
3. **schmidt2005: DOI exists and is missing.** 10.1147/rd.494.0709 (IBM J. Res. Dev. 49(4.5), 2005). ASME requires it, so add it. Crossref also gives pages 709-723, while the bib gives 709-722 (its comment says 722 deliberately). Check the article PDF for the last page.
4. **celik2008 (10.1115/1.2960953): Crossref has no author metadata**, so the 4-author list in the bib cannot be confirmed from Crossref. The DOI, title, journal, year and 130(7) 078001 match. The open question from the log (four authors versus six with Coleman and Raad) is still unresolved and needs the ASME landing page or PDF.
5. Minor, no action needed: Crossref's title for driver1985 has the typo "channelflow" (the bib is right). ishigami1990 has a null `issued` date in Crossref (the year 1990 comes from the container title). alkharabsheh2012 was printed in 2012 and put online in 2013 (the bib's 2012 is fine). pope2000 was printed in 2000 and put online in 2012 (fine). For kuzay2022data, the bib's "version 2" is not in the DataCite record (`version` is null), so it may be safer to drop it or confirm it on Zenodo.
6. Process notes: Crossref multi-DOI `filter=` calls sometimes silently returned the unfiltered default listing (186M results) instead of an error. Every DOI affected by this was re-queried one at a time and confirmed, so no result in the table depends on such a response.
