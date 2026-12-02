# 76. Фізична задача відбиття: нормальна енергія, Airy-поправка і глобальне граничне рівняння

2026-12-02. Продовження 66, 74–75. EXACT — диференціальна тотожність у вільному енергетичному представленні та локальне розділене Dirichlet-відбиття. NUMERICAL — спектральні квазістани Airy-модифікованої карти з фіксованим чергуванням. OPEN — точне глобальне ототожнення її з фізичним квантовим клином.

## 1. Нормальна енергія у фокусному представленні

H=−ℏ²Δ/2+y, енергія E, координати стінки (s,n), внутрішня нормаль ν=τ(−sin η,cos η), τ=+1 для α, −1 для β. H=Hs+Hn, Hs=−ℏ²∂s²/2+s sin η, Hn=−ℏ²∂n²/2+g_n n, g_n=τ cos η. Виключаємо вертикальну стінку (g_n=0) з Airy-формули. Fourier convention exp[i(ux+wy)/ℏ]. Вільна energy-shell solution у momentum chart a(u) exp(iF/ℏ), F=w³/6+(u²/2−E)w. З H−E=0 випливає iℏ∂w ψ̃=(E−(u²+w²)/2)ψ̃. P=−iℏ∂u. Hn у двох імпульсах дорівнює (−sinη u+cosη w)²/2+iℏ cosη(−sinη∂u+cosη∂w). Спряження через exp(iF/ℏ) дає точно
$$H_n=\sin\eta\cos\eta(P+G_\eta'(Q)),\quad G_\eta(Q)=EQ\cot\eta-\tfrac13Q^3\cot2\eta.$$
Перевірено SymPy modulo sin²+cos²−1. Для K=exp(iG/ℏ), K^{-1} P K=P+G', отже normal energy diagonalized by ℱK. Ця тотожність стосується коефіцієнтів вільних розв'язків (узагальнені energy eigenfunctions), не є унітарним перетворенням всього двовимірного Hilbert space клина. У поверненні 66 b — spectral variable of P in kicked representation; E_n=sinη cosη b; класична фізична гілка E_n>0. Вільний розділений Airy×Airy solution відповідає generalized eigenmode Hn; два локальні traveling components нормуємо як компоненти його Ai standing wave.

## 2. Точна локальна фаза Dirichlet-відбиття

ℓ=(ℏ²/(2|g_n|))^(1/3), z(n)=(g_n n−E_n)/(|g_n|ℓ), ζ=sign(g_n). Нормальна ODE точно Airy. W_in=Bi(z)+iζ Ai(z), W_out=Bi(z)−iζ Ai(z); за Wronskian потоки рівні за модулем, протилежні, W_in має від'ємний струм по n. Для амплітуд безпосередньо цих waves Dirichlet дає c_out/c_in=−W_in(0)/W_out(0). У convention коефіцієнтів двох компонент вільного Ai=(W_in−W_out)/(2iζ) (вже містить відносний мінус) відношення a_out/a_in є
$$R_\eta(E_n)=\frac{\mathrm{Bi}(-\xi)+i\zeta\mathrm{Ai}(-\xi)}{\mathrm{Bi}(-\xi)-i\zeta\mathrm{Ai}(-\xi)},\quad \xi=\frac{E_n}{|g_n|\ell}.$$
|R|=1 на дійсній осі; Ai і Bi не мають спільного нуля. Dirichlet condition exact for each separated mode. Physical traveling-branch interpretation for E_n>0; E_n<0 is formal phase extension, no classical impact. This choice of exact traveling waves is specified, not a uniqueness theorem for exact branch charts. For g_n>0 requiring decaying wave all the way beyond normal turning point would impose a_out=a_in; single reflection is local, not such a global condition.

S=4√2 E_n^(3/2)/(3|g_n|), T of 66 obeys −T=ζ S. From Airy asymptotics at fixed E_n>0, ℏ→0, ξ^(3/2)×2/3=S/(2ℏ), obtain
$$R_\eta=e^{i\zeta\pi/2-iT/\hbar}\exp[-i\zeta\,5\hbar/(18S)+O((\hbar/S)^3)].$$
The odd next phase term follows from the real alternating sine/cosine Airy expansion; not uniform near grazing. DLMF §9.7 https://dlmf.nist.gov/9.7. Thus the previous multiplier is the leading phase modulo the chosen constant Maslov/Dirichlet reference; not exact wave reflection at finite ℏ. Corrected local candidate:
$$M_{\eta,A}=K^{-1}\mathcal F^{-1}R_\eta(\sin\eta\cos\eta\,b)\mathcal F K.$$
Unitary on L²(R) with the specified real-axis multiplier. Exact single-wall separated reflection, but gluing different exact incoming/outgoing charts, ray selection, evanescence, corner diffraction, and global energy quantization remain open. Do not identify product Mβ,A Mα,A with exact physical wedge evolution without further argument.

## 3. Checks of single-wall phase and orthogonal wedge

Executed python research/scripts/76/airy_wall.py, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. Symbolic PASS. Angles/normal orientation (30,+),(72.6868513233,+),(107.3131486767,−),(140,−),(110,+), normal energy .23, h=.01,.005,.0025,.00125. At smallest h, phase difference after subtracting ζπ/2−T/h divided by h: −1.15653446,−.39744158,−.39744158,−1.02302712,+.45677249; predictions −1.15659855,−.39744418,−.39744418,−1.02307148,+.45677644. Unit modulus within 1e−14. Sign also checked for g_n<0.

For α=π/4, β=3π/4, orthogonal inward normals, H separates into two independent positive-slope quantum bouncers (g=1/√2). On fixed E energy chart Hn,α=(P+E)/2, Hn,β=(E−P)/2 commute. Dirichlet + decay impose Rα=Rβ=1 individually, hence Ai zero conditions. Exact spectrum E_{jk}=gℓ(a_j+a_k), a_j>0 with Ai(−a_j)=0. This is known separable control, not discovery. Product Rβ Rα=1 alone is NOT sufficient; can admit spurious combinations. At h=.02, gℓ=.0464158883361:
|j|exact normal energy|leading EBK energy|uncorrected phase error (radians)|
|---:|---:|---:|---:|
|1|.10852533248177348|.10769650179907586|.05450424467696794|
|2|.1897458049225188|.18946083788327397|.02481690316314157|
|3|.2562416885337943|.2560840622512396|.015955731593178195|
|5|.3687340175067092|.36865757407456873|.009283340196266367|
|8|.510970434827632|.51093057157078|.00569891512727937|
Numerically R−1 within 4.56e−11 (precision of scipy ai_zeros, not a nonzero theoretical error). Corrected condition exactly recovers the known Airy zeros analytically.

## 4. Airy-corrected six-impact map: numerical comparison

Executed OPENBLAS_NUM_THREADS=1 python research/scripts/76/compare.py 0,32768,128,1.5 .1,32768,128,1.5 .1,65536,136,2. Same versions of NumPy/SciPy as above, deterministic. As 75: ε=.0004, η_rot=.04, ℏ=.00012724666631028046, scale W/ℏ=.0017858941044090935, f=−.17811051875570882. δ=0 or .00005493930299617383. 128 Hermite basis, FFT grid N32768 box [−1.5,1.5), reference six rotor eigenstates. Ritz via sine generator then U projected on selected subspace. Verify residual in full FFT space. Variant 1 original extended phase (longdouble argument); variant 2 full Airy ratio with constant exp(−iζπ/2) removed for comparison; direct scipy airy for z≤0, airye stable ratio at z>0. Both unitary discretizations (modulus error <1e−14). Different continuations on nonphysical branch; not a proof that this is irrelevant globally. Results normalized relative phases as −Δarg/(W/ℏ):
|ρ|variant|max full residual|lower three width|gap between triples|six width|
|---:|---:|---:|---:|---:|---:|
|0|1|5.702e−15|.0224794067645|.0382047154791|.0900348306727|
|0|2|4.127e−12|.0224534224812|.0382708023232|.0900458368522|
|.1|1|5.951e−15|.000642213977454|.678013584202|.690648453564|
|.1|2|4.093e−12|.000641926614280|.678005727906|.690634994315|
Airy phase sextet width change +0.0122%, triplet width −0.04475%. At ρ=.1 Airy relative levels (0,.000530210344,.000641926614,.678647655,.680620678,.690634994). Larger N65536, n136, box2: Airy residual 3.769e−12, width .000641926710019, gap .678005727845, total width .690634994218. Width difference ~9.6e−11 normalized. All six phases still resolved compared to residual. Direct Airy double precision may introduce larger phase roundoff; no higher precision Airy calculation or very narrow η_rot=.01 test here. The numerical test concerns corrected abstract alternating map, not actual PDE spectrum. It provides a nontrivial robustness check for the local wave correction.

## 5. Exact global boundary formulation (not numerically solved)

Use full-plane limiting resolvent G_E=(H−E−i0)^−1. Fourier in x, ℓ0=(ℏ²/2)^(1/3), z_y=(y+u²/2−E)/ℓ0. The one-dimensional Green function for y is
$$g_u(y,y')=\frac{2\pi\ell_0}{\hbar^2}\,[\mathrm{Bi}(z_{y_<})+i\mathrm{Ai}(z_{y_<})]\mathrm{Ai}(z_{y_>}).$$
Ai decays at +∞, Bi+iAi outgoing at −∞. Wronskian gives derivative jump −2/ℏ². Then
$$G_E(\mathbf r,\mathbf r')=\frac1{2\pi\hbar}\int_\mathbb R e^{iu(x-x')/\hbar}g_u(y,y')\,du.$$
Interpret distributionally/limiting absorption, including logarithmic diagonal singularity. For a physical Dirichlet eigenfunction ψ in Ω, its extension by zero satisfies (H−E)ψ_ext=(ℏ²/2)∂ν_out ψ δ_boundary. Thus reconstruction by limiting resolvent (full-plane H has no L² eigenstates) gives a single-layer density j=(ℏ²/2)∂ν_out ψ. Trace zero on both rays yields
$$\sum_{j=1}^2\int_0^\infty G_E(r_i(s),r_j(s'))\,j_j(s')\,ds'=0,\quad i=1,2.$$
r_i(s)=s(cosη_i,sinη_i). Conversely a density solving this and reconstructing a nonzero interior L² Dirichlet solution in operator domain supplies an eigenfunction. These additional conditions are important (potential spurious layer nullspaces, corner regularity, exterior solutions). This formulation includes self-wall terms and does not presuppose a sequence of wall hits. No boundary integral quadrature, eigenvalue calculation, or proof of global equivalence to corrected product yet. Standard boundary-layer method, not novelty claim.

## 6. Literature/scope

Szeredi, Lefebvre, Goodings, Application of Bogomolny’s transfer operator to semiclassical quantization of a chaotic system, Phys Rev Lett 71 (1993) 2891, https://doi.org/10.1103/PhysRevLett.71.2891; Szeredi–Goodings PRE 48 3529, https://doi.org/10.1103/PhysRevE.48.3529; Nonlinearity 7 (1994), https://doi.org/10.1088/0951-7715/7/5/012. Checked accessible abstracts: previous semiclassical wedge quantization is established. Airy functions, separated hard-wall bouncer, Green representation all standard ingredients. Specific normal-energy conjugation and Airy-corrected focal map priority not established. Full articles not audited. Next: independently solve physical boundary/PDE spectrum (separable check, then near 1:6), establish physical branch chart matching and energy dependence before comparing actual eigenenergy multiplets. Manuscript unchanged.
