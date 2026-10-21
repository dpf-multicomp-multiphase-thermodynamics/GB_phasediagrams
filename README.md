# GB_phasediagrams
The current code is developed based on the density-based thermodynamics and phase-field framework for CALPHAD-integrated Grain Boundary Thermodynamic modelling.
It provides codes for constructing phase diagrams of ternary systems (bulk and grain boundary) using free energy data. Convex hulls are built with the Qhull package, and ternary diagrams are plotted using the mpltern library. The tool supports thermodynamic studies of interface phase stability.

XXX Dear JM: Model and concept section and citations needed (model paper, joint papers) XXX

## 📚 Dependencies and Attribution

This project uses the following third-party tools:

### Qhull

- **Usage**: Used for convex hull construction via `qconvex.exe`.
- **Website**: http://www.qhull.org/
- **Project**: https://github.com/qhull/qhull/wiki
- **License**: https://github.com/qhull/qhull?tab=License-1-ov-file

**Citation:**
> Barber, C. B., Dobkin, D. P., & Huhdanpaa, H. (1996). The quickhull algorithm for convex hulls. ACM Transactions on Mathematical Software (TOMS), 22(4), 469-483. https://doi.org/10.1145/235815.235821

---

### mpltern

- **Usage**: Used for plotting ternary plots in Python.
- **Website**: https://mpltern.readthedocs.io/en/latest/#
- **Project**: https://github.com/yuzie007/mpltern/tree/1.0.4
- **License**: https://github.com/yuzie007/mpltern/blob/1.0.4/LICENSE

**Citation:**
> Yuji Ikeda. (2024). yuzie007/mpltern: 1.0.4 (1.0.4). Zenodo. https://doi.org/10.5281/zenodo.11068993

---

### matplotlib

- **Usage**: Used for plotting phase diagrams and visualizations.
- **Website**: https://matplotlib.org/stable/
- **License**: https://matplotlib.org/stable/project/license.html

**Citation:**
> J. D. Hunter, "Matplotlib: A 2D Graphics Environment," in Computing in Science & Engineering, vol. 9, no. 3, pp. 90-95, May-June 2007, doi: 10.1109/MCSE.2007.55.
