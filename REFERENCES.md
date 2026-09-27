# References and implementation leads

## Supplied literature

- Vallejos-Burgos, F.; Yost, M.; Abrahamson, J. **Thermodynamics of SiC sublimation in PVT crystal growth.** Journal of Crystal Growth 694 (2026) 128763. DOI: 10.1016/j.jcrysgro.2026.128763.
- Tairov, Yu. M.; Tsvetkov, V. F. **General principles of growing large-size single crystals of various silicon carbide polytypes.** Journal of Crystal Growth 52 (1981) 146-150.
- Tairov, Yu. M.; Tsvetkov, V. F. **Progress in controlling the growth of polytypic crystals.** 1983 review supplied earlier in the project discussion.
- Camarda, M.; La Magna, A.; Fiorenza, P.; Giannazzo, F.; La Via, F. **Defect formation and evolution in the step-flow growth of silicon carbide: A Monte Carlo study.** Journal of Crystal Growth 310 (2008) 971-975.
- Guo, H.-J. et al. **A competitive lattice model Monte Carlo method for simulation competitive growth of different polytypes in close-packed crystals: 4H and 6H silicon carbide.** Computational Materials Science 100 (2015) 159-165. DOI: 10.1016/j.commatsci.2014.11.056.
- Yang, N. et al. **A study of nucleation at initial growth stage of SiC single crystal by physical vapor transport.** Journal of Crystal Growth 585 (2022) 126591. DOI: 10.1016/j.jcrysgro.2022.126591.
- Ai, W. et al. **Kinetic Monte Carlo study on the island shape evolution of the SiC crystal during the sub-monolayer nucleation growth.** Journal of Crystal Growth 654 (2025) 128075.
- Shiramomo, T.; Gao, B.; Mercier, F.; Nishizawa, S.; Nakano, S.; Kakimoto, K. **Study of the effect of doped impurities on polytype stability during PVT growth of SiC using 2D nucleation theory.** Journal of Crystal Growth 385 (2014) 95-99. DOI: 10.1016/j.jcrysgro.2013.03.036.
- Shiramomo, T.; Gao, B.; Mercier, F.; Nishizawa, S.; Nakano, S.; Kangawa, Y.; Kakimoto, K. **Thermodynamical analysis of polytype stability during PVT growth of SiC using 2D nucleation theory.** Journal of Crystal Growth 352 (2012) 177-180. DOI: 10.1016/j.jcrysgro.2012.01.023.
- Kakimoto, K.; Gao, B.; Shiramomo, T.; Nakano, S.; Nishizawa, S.-i. **Thermodynamic analysis of SiC polytype growth by physical vapor transport method.** Journal of Crystal Growth 324 (2011) 78-81. DOI: 10.1016/j.jcrysgro.2011.03.059.
- Kakimoto, K.; Nakano, S. **Thermodynamical analysis of polytype stability during top-seeded solution growth of SiC using 2D nucleation theory.** Journal of Crystal Growth 670 (2025) 128332. DOI: 10.1016/j.jcrysgro.2025.128332.

## Additional literature to retrieve / use

- Borysiuk / Sołtys / Krukowski et al. **Role of structure of C-terminated 4H-SiC(000-1) surface in growth of graphene layers: transmission electron microscopy and density functional theory studies.** arXiv:1109.6916. C-face diffusion/reconstruction prior.
- Krukowski, S. S.; Sołtys, J.; Piechota, J. **Intrasurface electron transition contribution to energy of adsorption of silicon at the SiC(0001) surface – A DFT study.** Journal of Crystal Growth 468 (2017). DOI: 10.1016/j.jcrysgro.2016.10.012.
- Seino, K.; Oshiyama, A. **Microscopic mechanism of adatom diffusion on stepped SiC surfaces revealed by first-principles calculations.** Applied Surface Science 561 (2021) 149927. DOI: 10.1016/j.apsusc.2021.149927.
- Ai, W.; Chen, X.; Feng, J. **Early stage nucleation mechanism for SiC(0001) surface epitaxial growth.** Journal of Vacuum Science & Technology A 40, 033201 (2022). DOI: 10.1116/6.0001684.

## KMC software candidates

- kmos: https://github.com/mhoffman/kmos
- SPPARKS: https://github.com/spparks/spparks
- KMCLib: https://github.com/leetmaa/KMCLib
- kmcos: https://github.com/kmcos/kmcos

The default recommendation in `task.md` is a Python/Numba reference model first, with kmos/SPPARKS evaluated as optional backends after the event model is validated.
