                                                      markdown                                                       
---------------------------------------------------------------------------------------------------------------------
 # GAP-CAD-B2-MESH-FORMAT-MATRIX: six-format round-trip fidelity (m17483)                                           +
                                                                                                                    +
 ## 1. Case                                                                                                         +
 Surface exchange matrix for a CAD/mesher handoff: three closed watertight bodies (cube edge 2 m; icosphere r=1 m,  +
 2 subdivisions, 320 facets; torus R=1 m, r=0.3 m, 64x32, 4096 facets, genus 1) through six formats —               +
 STL, OBJ, VTK, SU2, CGNS, Gmsh. References: SU2 v7 mesh-file grammar (fetched, sha256 in specs/manifest.json),     +
 CGNS SIDS + SIDS-to-HDF5 (fetched), Gmsh MSH 2.2 grammar (not fetched: gmsh.info timed out), meshio 5.3.5 source   +
 read as the open-source baseline, divergence-theorem volume and Euler characteristic as textbook identities.       +
                                                                                                                    +
 ## 2. Method                                                                                                       +
 Native writers/readers: binary STL; OBJ v/f; legacy ASCII VTK POLYDATA; SU2 NDIME=3/NPOIN/NELEM=0 + one            +
 MARKER_TAG with element type 5 (0-based); CGNS HDF5 SIDS unstructured zone with TRI_3 = type 5 and 1-based         +
 connectivity; Gmsh MSH 2.2 element type 2. Lossless formats write 17 significant digits. Fidelity is measured by   +
 compare_meshes: volume relative error, vertex bijection + unordered face multiset + watertight + boundary edges +  +
 Euler characteristic, and oriented face multiset + flipped count + signed-volume sign.                             +
                                                                                                                    +
 ## 3. Results (18 cells)                                                                                           +
 | geometry | format | volume rel err | topology | orientation | verdict |                                          +
 |---|---|---|---|---|---|                                                                                          +
 | cube | stl | 0.000e+00 | PASS | PASS | GREEN |                                                                   +
 | cube | obj | 0.000e+00 | PASS | PASS | GREEN |                                                                   +
 | cube | vtk | 0.000e+00 | PASS | PASS | GREEN |                                                                   +
 | cube | su2 | 0.000e+00 | PASS | PASS | GREEN |                                                                   +
 | cube | cgns | 0.000e+00 | PASS | PASS | GREEN |                                                                  +
 | cube | gmsh | 0.000e+00 | PASS | PASS | GREEN |                                                                  +
 | icosphere | stl | 1.311e-08 | PASS | PASS | GREEN |                                                              +
 | icosphere | obj | 0.000e+00 | PASS | PASS | GREEN |                                                              +
 | icosphere | vtk | 0.000e+00 | PASS | PASS | GREEN |                                                              +
 | icosphere | su2 | 0.000e+00 | PASS | PASS | GREEN |                                                              +
 | icosphere | cgns | 0.000e+00 | PASS | PASS | GREEN |                                                             +
 | icosphere | gmsh | 0.000e+00 | PASS | PASS | GREEN |                                                             +
 | torus | stl | 6.912e-10 | PASS | PASS | GREEN |                                                                  +
 | torus | obj | 0.000e+00 | PASS | PASS | GREEN |                                                                  +
 | torus | vtk | 0.000e+00 | PASS | PASS | GREEN |                                                                  +
 | torus | su2 | 0.000e+00 | PASS | PASS | GREEN |                                                                  +
 | torus | cgns | 0.000e+00 | PASS | PASS | GREEN |                                                                 +
 | torus | gmsh | 0.000e+00 | PASS | PASS | GREEN |                                                                 +
                                                                                                                    +
 18/18 green; worst volume error 1.311e-08 (STL float32); 0 flipped faces; 0 unmatched vertices; 0 boundary edges;  +
 Euler 2/2/0 preserved.                                                                                             +
                                                                                                                    +
 ## 4. Figures                                                                                                      +
 volume_error.png, fidelity_grid.png, convergence.png (embedded).                                                   +
                                                                                                                    +
 ## 5. Notes / limitations                                                                                          +
 meshio 5.3.5 cannot carry a surface SU2 mesh (writer TypeError at su2/_su2.py:319; reader StopIteration on NELEM=0)+
 and its CGNS module is a tetra-only stub, so those routes are implemented from the specifications and their        +
 third-party cross-check is WITHHELD; VTK export is legacy ASCII POLYDATA (meshio 5.3.5 reads only grid datasets and+
 emits VTK-5.1 OFFSETS), Gmsh export is MSH 2.2 (meshio writes 4.1). No libcgns here, so CGNS external-kernel       +
 validation is WITHHELD; SU2 solvers need volume cells, which the writer does not fabricate (NOT_SUPPORTED).        +
                                                                                                                    +
 ## 6. Error verdict                                                                                                +
 Acceptance: volume/topology/orientation unchanged for 6 formats x 3 geometries. Met 18/18. Key quantity = relative +
 volume error: worst 1.311e-08 (< 1e-3 acceptance, < 3 % ecosystem line, also < 1e-6). Topology and orientation:    +
 exact match in all cells (0 flipped, 0 unmatched). Explicitly: yes, all key quantities are <3 %.
(1 row)

