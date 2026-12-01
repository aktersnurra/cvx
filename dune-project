(lang dune 3.21)

(name cvx)

(generate_opam_files true)

(source
 (github aktersnurra/cvx))

(authors "Gustaf Rydholm <gustaf@gustafrydholm.xyz>")

(maintainers "Gustaf Rydholm <gustaf@gustafrydholm.xyz>")

(license MIT)

(package
 (name cvx)
 (synopsis "Typed convex optimization for OCaml")
 (description
  "Convex optimization in which the convexity of the objective and of every constraint is checked by the type checker. Pure OCaml; solvers are separate packages.")
 (depends
  (ocaml (>= 5.3))
  (alcotest :with-test)
  (hegel (and (>= 0.25.0) :with-test)))
 (tags
  (optimization "convex-optimization")))

(package
 (name cvx-osqp)
 (synopsis "OSQP solver for cvx")
 (description
  "Bindings to the OSQP quadratic programming solver. Requires OSQP 1.0 installed on the system.")
 (depends
  (ocaml (>= 5.3))
  (cvx (= :version))
  (ctypes (>= 0.20))
  ctypes-foreign
  (alcotest :with-test))
 (tags
  (optimization "quadratic-programming" osqp)))

(package
 (name cvx-scs)
 (synopsis "SCS solver for cvx")
 (description
  "Bindings to the SCS conic solver. Requires SCS 3.3 installed on the system.")
 (depends
  (ocaml (>= 5.3))
  (cvx (= :version))
  (ctypes (>= 0.20))
  ctypes-foreign
  (cvx-osqp (and (= :version) :with-test))
  (alcotest :with-test)
  (hegel (and (>= 0.25.0) :with-test)))
 (tags
  (optimization "conic-programming" scs)))

(package
 (name cvx-clarabel)
 (synopsis "Clarabel solver for cvx")
 (description
  "Bindings to the Clarabel interior-point conic solver. Requires the C library of Clarabel.cpp 0.11, built with semidefinite support, installed on the system.")
 (depends
  (ocaml (>= 5.3))
  (cvx (= :version))
  (ctypes (>= 0.20))
  ctypes-foreign
  (alcotest :with-test))
 (tags
  (optimization "conic-programming" clarabel)))

(package
 (name cvx-allocation)
 (synopsis "Portfolio optimization on cvx")
 (description
  "Risk measures, costs, constraints and formulations for convex portfolio optimization, as cvx expressions. Solvers are separate packages.")
 (depends
  (ocaml (>= 5.3))
  (cvx (= :version))
  (cvx-osqp (and (= :version) :with-test))
  (cvx-scs (and (= :version) :with-test))
  (alcotest :with-test)
  (hegel (and (>= 0.25.0) :with-test)))
 (tags
  (optimization portfolio finance)))
