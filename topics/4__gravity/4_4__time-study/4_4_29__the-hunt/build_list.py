# One-off: wrote the first 100 rows of candidates.csv (Dec 1, 2026). Every candidate is a noun: a physical object or
# structure (Brennan: "it needs to be a noun and it needs to be not just a property"). Add new rows to candidates.csv
# directly (next id, whose = your name), then run render.py. fit: 5 = known to give both from one mechanism,
# 4 = gives both with one open step, 3 = gives one and plausibly the other, 2 = gives one, 1 = outlandish.
import csv
C, B = "Claude", "Brennan"
rows = [
# (noun, what it is, how probability comes out, how information comes out, link from, whose, fit, why this fit)
# ---- Brennan's
("A tight coil", "A thread wound in very tight turns, read mod one turn", "Odds from how the turns line up when added (\"a mod over a very tight coil\")", "How many turns it takes to tell two coils apart", "Brennan, Dec 1 call; this page D10 (Cornu spiral)", B, 4, "The pull onto the least-action path is checked; the bits side is untested"),
("The time helix", "Each thing's history as a helix in time, with a second (mixing) axis", "The second axis moves odds between readings (\"the pull of probability\")", "Its winding records elapsed time; turns are ticks", "Brennan, Dec 1 call; 4.4.2.2, this page D9", B, 4, "Flow = W|a||b| sin(phase gap) checked; information side untested"),
("The log", "An append-only record of every write, never erased", "Odds as the share of logs consistent with what is written so far", "Each entry is information; entropy is how scattered the entries are", "Brennan, Nov 30 call; 4.4.19, 4.4.28", B, 4, "Collapse = conditioning on the log (4.4.28); needs a rule for which entry"),
("The log's writer", "Whatever appends the entries, hidden under the log", "Its hidden choices look like dice from inside the log", "Its state is the hidden information", "Brennan, Dec 1 (writer hunt); 4.4.26", B, 3, "4.4.26 shows the order and dice stay hidden; no square yet"),
("A Planck grain of spacetime", "Spacetime made of smallest grains (\"discrete at the Planck scale\")", "Odds as how many grains each outcome takes up", "One bit (one write) per grain", "Brennan, Dec 1 call; 4.4.25, 4.4.27", B, 3, "Bits per grain natural; odds need more (D5: mass can't sit on one grain)"),
("A hat-like aperiodic tile", "One tile shape covering the plane, never repeating (\"like the hat tile\")", "Fixed frequencies of each tile orientation", "The pattern never repeats, so its description keeps growing", "Brennan, Dec 1 call (asked); Smith et al. 2023", B, 2, "Has both kinds of number, nothing quantum"),
("A number as a full structure", "Each number stores every rung it was built from (\"full dimensional structures\")", "Odds as how the rungs stack", "Every rung kept is information", "Brennan, Dec 1 call; 4.1.4", B, 2, "Stores information; the odds link is a guess"),
("A node of a distributed system", "Reality as many nodes keeping causal consistency", "Odds as which replica wins before they agree", "Messages between nodes carry the bits", "Brennan, Dec 1 call", B, 2, "Suggestive; no known route to Born odds"),
# ---- coils, threads, knots
("A coiled thread", "A thin strand wound into a coil, laid along each path", "Turns = probability: how the turns of many threads line up", "Crossings = information: how often threads cross", "Starter (ours); Brennan's tight coil", C, 4, "Same object as his coil, with crossings added as the bits"),
("A knot", "A closed thread tied so it can't be undone without cutting", "Odds as the chance a random closed thread is a given knot type", "The knot's invariants (crossing number) are robust bits", "Starter (ours); Kelvin 1867 vortex atoms", C, 3, "Knots carry robust information; odds only statistically"),
("A braid of history strands", "Histories as strands that wind round each other", "Evaluating the braid (Jones polynomial) gives outcome odds, as in topological quantum computing", "The braid word's length is the information", "Starter (ours); Freedman–Kitaev–Larsen–Wang 2003", C, 4, "Known: braids of anyons do produce quantum odds"),
("A rope with twist and writhe", "A ribbon whose linking splits into twist plus writhe", "Twist as the phase that sets odds", "Writhe as the shape that records the path", "Călugăreanu–White theorem (Lk = Tw + Wr)", C, 3, "Gives Brennan's 'twist' a host object; untested"),
("A Möbius strip", "A band with a half twist: two trips round to return", "Spinor sign flips that make odds interfere", "One bit: which side you are on", "Spinors, 720° rotation", C, 2, "A sign, not a measure"),
("A Hopf fibration", "Circles (fibres) over each point of a sphere, all linked", "The base point gives the odds (Bloch sphere)", "The fibre circle is the phase; linking is topological information", "Hopf 1931; qubit geometry", C, 3, "Exactly the qubit's shape: odds below, phase above"),
("A hopfion", "A knotted soliton of field lines", "Odds of its knot states", "Its linking number is conserved information", "Faddeev–Niemi 1997", C, 2, "Robust information, odds unclear"),
("A knotted light field", "Light whose field lines form knots", "Photon odds as usual", "The knot carries topological bits", "Irvine–Bouwmeester 2008", C, 2, "Real object, information only"),
# ---- vortices and fluid vacuum
("A vortex ring in a fluid-like vacuum", "A smoke-ring-like loop in a vacuum that behaves as a fluid", "Odds from how the ring's circulation splits", "Circulation comes in whole units: bits", "Starter (ours); Kelvin; 6.2.7", C, 3, "Quantized circulation is real; odds side open"),
("A quantized vortex in a superfluid", "A thread of zero density with whole units of circulation", "Phase winds round it; odds from the condensate", "Its winding number is a conserved integer", "Onsager, Feynman (helium II)", C, 3, "A real coil in a real quantum fluid"),
("A superfluid vacuum", "The vacuum as a quantum fluid with particles as excitations", "Excitations inherit quantum odds from the fluid", "Defects and windings store information", "Volovik 2003", C, 3, "Gives gravity analogues; odds not derived"),
("A Bose–Einstein condensate", "Many atoms in one wave, used to mimic curved spacetime", "Analog Hawking radiation has thermal odds", "Entanglement across the analog horizon", "Steinhauer 2016; analog gravity", C, 3, "Shows both at an analog horizon"),
("A walking droplet", "An oil drop bouncing on a bath, steered by its own wave", "Its long-run statistics follow wave-like odds (orbits, double slit claims)", "Its wave field stores its past path (memory)", "Couder–Fort 2006; Bush 2015", C, 4, "A real object giving wave-like odds from determinism; exact Born match disputed"),
("A pilot wave", "A real wave guiding a real particle", "The particles' density follows |ψ|²", "The wave's shape carries the information", "de Broglie 1927; Bohm 1952", C, 4, "Odds from the wave; equilibrium must be assumed or reached"),
("A Bohmian particle", "A hidden point moving deterministically under the pilot wave", "Relaxes to |ψ|² by mixing (quantum equilibrium)", "Coarse-grained entropy rises as it relaxes (an H-theorem)", "Valentini 1991; Valentini–Westman 2005", C, 5, "Known: one relaxation gives the Born odds and an entropy rise"),
("A soliton", "A self-holding wave lump that keeps its shape", "Its position spread gives odds", "Its conserved charges are bits", "Zabusky–Kruskal 1965", C, 2, "Object-like wave; little on odds"),
("A spinning soliton bubble", "The Bartnik–McKinnon lump (the twist bubble from Dec 1)", "None known", "Its winding states", "Bartnik–McKinnon 1988; Dec 1 main chat", C, 1, "Kept for the story; unstable, no odds"),
("A skyrmion", "A twisted knot of a field that acts like a particle", "Quantized, it gives a fermion's odds", "Its winding number is baryon number", "Skyrme 1961", C, 2, "A twist that is a particle; information only"),
("A magnetic monopole", "A source of magnetic field lines", "Its existence would quantize charge (Dirac)", "Charge units are bits", "Dirac 1931", C, 2, "Ties to Brennan's charge hunch; no odds"),
("An instanton", "A tunnelling event in imaginary time, as an object", "Tunnelling odds e^(−S/ħ)", "Its topological charge", "Belavin et al. 1975; Coleman", C, 3, "Odds as the law's real-dial weight; bits topological"),
("A cosmic string", "A thin line of trapped early-universe energy", "None directly", "A conical deficit records it", "Kibble 1976", C, 1, "Hypothetical and silent on odds"),
("A domain wall", "A boundary between two vacua", "Which side wins sets odds", "One bit per domain", "Kibble; Zurek 1985", C, 2, "Classical bits"),
("A false-vacuum bubble", "A bubble of lower vacuum that grows", "Nucleation odds e^(−S/ħ)", "Bubble count as information", "Coleman 1977", C, 2, "Odds formula only"),
# ---- quantum objects
("A qubit", "The smallest quantum two-level system", "Odds as the squared overlaps", "At most one bit read out (Holevo)", "Quantum information", C, 3, "Has both, but it is the thing to explain"),
("An entangled pair", "Two parts sharing one state", "The shared weights are each part's odds", "The same weights give the entanglement entropy", "Schmidt; Brennan's superposition = entanglement hunch", C, 4, "Literally the same numbers; doesn't say why the square"),
("An anyon", "A 2D quasiparticle whose swaps act as braids", "Braiding sets the odds of fusion outcomes", "Its fusion channel stores protected bits", "Kitaev 2003", C, 4, "Real (in fractional quantum Hall) and gives both"),
("A Majorana mode", "Half of a fermion at each end of a wire", "Parity odds", "One protected bit per pair", "Kitaev 2001", C, 2, "Information only"),
("A photon", "A quantum of light", "Detection odds |amplitude|²", "Polarization bits", "Standard QM", C, 2, "Shows both; explains neither"),
("A graviton", "The hypothetical quantum of gravity", "Would give gravity quantum odds", "Would carry spacetime information", "Perturbative quantum gravity", C, 2, "Unseen; would tie gravity in"),
("A phonon", "A quantum of sound in a crystal", "Thermal odds of occupation", "Heat carried in bits", "Debye; Einstein", C, 2, "Emergent particle; thermal only"),
("A gluon flux tube", "The string of colour field between quarks", "Breaking odds", "String states", "QCD; Nambu (Brennan named gluons)", C, 2, "A real string; no odds source"),
("A quark", "A confined constituent of protons", "Usual quantum odds", "Colour and flavour bits", "QCD", C, 1, "No new link"),
("A neutrino", "A particle whose flavour changes as it flies", "Flavour odds from two helices winding at different rates: sin²(Δm²L/4E)", "Flavour is one of three", "Pontecorvo; Super-Kamiokande 1998", C, 4, "A real object where odds come from a winding gap, like this page's D9"),
("A kaon", "A meson oscillating between particle and antiparticle", "Odds from the beat of two clocks", "Strangeness bit", "Gell-Mann–Pais 1955", C, 3, "Same mechanism as the neutrino"),
("A de Broglie clock", "The internal clock every massive particle carries at mc²/h", "Odds from the clock's phase when paths meet", "Its ticks count proper time", "de Broglie 1924; Pikovski et al. 2015", C, 4, "Each particle's clock is the time helix; this page D8 uses it"),
("A zitterbewegung loop", "The electron's jitter: a tiny loop at light speed", "Phase of the loop sets the odds", "The loop's turns are the clock", "Schrödinger 1930; Hestenes 1990", C, 3, "A helix inside the electron; a model, not settled"),
("A spinor", "An object that returns only after two full turns", "Odds from its half-angle overlaps (cos² θ/2)", "Its sign is a hidden bit", "Cartan; Dirac", C, 3, "The half-angle is where the square shows"),
("An atom's standing wave", "An electron's wave closing on itself round the nucleus", "Orbital odds |ψ|²", "Quantum numbers count the windings", "de Broglie, Bohr", C, 3, "A coil closing on itself gives the whole numbers"),
("A superconducting loop", "A ring where the phase must close: flux in whole quanta", "Flux-qubit odds", "Each flux quantum is a bit", "London; flux qubits", C, 3, "A closed coil giving quantized bits"),
("A Josephson junction", "A thin barrier where two phases meet", "Current set by sin(phase gap)", "The phase difference as a stored value", "Josephson 1962", C, 3, "The same sine as this page's flow law"),
("A cavity mode", "One standing wave of light in a box", "Photon-number odds", "Number states as bits", "Cavity QED", C, 2, "Standard"),
("A wave packet", "A lump of wave moving as a particle", "|ψ|² across space", "Its width trades against momentum bits", "Standard QM; this page D11", C, 2, "Shows both, explains neither"),
# ---- spacetime atoms and quantum gravity objects
("An atom of spacetime (a log cell)", "The log's cell as an object: one unit of spacetime that frames agree on", "Each cell writes with chance (ℓ_P|∇Δm|)²/8π per tick (Penrose's clock)", "One write = one bit", "Starter (ours); 4.4.25; this page D2", C, 4, "Exact identity with Diósi–Penrose; mass must spread over ~10²⁴ cells (D5)"),
("A causal-set element", "A point of spacetime with only before/after links", "Random sprinkling: Poisson odds", "Count of elements = volume, so bits = volume", "Bombelli–Lee–Meyer–Sorkin 1987; 4.4.27", C, 4, "One random process gives both"),
("A growing causal set", "Spacetime born one element at a time", "Each birth has odds (Rideout–Sorkin)", "Each birth is one entry", "Rideout–Sorkin 2000", C, 4, "Brennan called it 'one step above mine'"),
("A spin network", "A graph with spins on its edges (Penrose)", "Angle odds from pure counting of spin combinations", "Edges and spins count area as bits", "Penrose 1971; 4.5.5", C, 4, "Known odds from counting; already in the repo"),
("A spin foam", "The history of a spin network, as a 2D complex", "Amplitudes for each history", "Faces count area", "Reisenberger–Rovelli 1997", C, 3, "Gives amplitudes; odds via the square"),
("A string", "A tiny vibrating loop or segment", "Its modes give particle odds", "Microstate counts give black-hole entropy", "String theory; Strominger–Vafa 1996", C, 3, "Gives entropy counts; odds standard"),
("A brane", "A membrane-like extended object", "Open-string odds on it", "Brane microstates count entropy", "Polchinski 1995", C, 2, "Information by counting"),
("A world sheet", "The surface a string sweeps out", "Path-sum weights over sheets", "Its genus counts loops", "String theory", C, 2, "Weights, not odds"),
("A twistor", "A light ray as the basic point (Penrose)", "Amplitudes as twistor integrals", "Helicity bits", "Penrose 1967", C, 2, "Geometry of amplitudes"),
("An amplituhedron", "A geometric shape whose volume is a scattering amplitude", "Amplitude = volume; odds = its square", "Its cells count terms", "Arkani-Hamed–Trnka 2014", C, 3, "Amplitudes as volumes of an object"),
("A wormhole", "A tunnel joining two regions (ER = EPR)", "Entangled odds of its two mouths", "Its length grows with complexity", "Maldacena–Susskind 2013", C, 3, "Entanglement as geometry"),
("A black hole", "A region light can't leave", "Hawking radiation has thermal odds", "Area/4 in Planck units counts its bits", "Bekenstein 1973; Hawking 1975", C, 4, "Both from one object, though thermal odds aren't Born odds"),
("A horizon pixel", "One Planck-area patch of a horizon holding one bit", "Odds as the share of pixels per outcome", "One bit per pixel", "'t Hooft 1993; Susskind 1995", C, 3, "Information exact; odds a guess"),
("A holographic screen", "A surface encoding everything inside it", "Odds of bulk states", "Entropy ≤ area/4", "Bousso 1999", C, 3, "Information bound only"),
("A tensor-network node", "One tensor in a network that builds space from entanglement", "Contracted network gives amplitudes", "Bonds cut count entropy (area)", "Swingle 2012; Ryu–Takayanagi 2006", C, 3, "A discrete object carrying both"),
("A quantum code block", "Bulk information spread redundantly over a boundary", "Recovery odds", "Protected logical bits", "Almheiri–Dong–Harlow 2015", C, 2, "Information only"),
("A graph that cools into space", "Spacetime as a graph that settles to low dimension", "Edge odds", "Graph structure as bits", "Konopka–Markopoulou–Smolin 2006", C, 2, "Model with both, untested"),
("A rewriting hypergraph", "Spacetime as a hypergraph updated by rules", "Odds from counting branches of updates", "Each update is one entry", "Wolfram 2020", C, 3, "Branch counting gives both; not peer reviewed physics"),
("Spacetime foam", "Spacetime boiling with tiny wormholes at small scales", "Fluctuation odds", "Topology changes as bits", "Wheeler 1955", C, 2, "Picture, little math"),
("A light cone", "The set of places a signal can reach", "Odds limited to inside it", "Information can't leave it", "Relativity; Brennan's write speed", C, 2, "Sets limits, not values"),
("A world line", "One thing's path through spacetime", "Path-sum weight e^(iS/ħ) along it", "Proper time along it", "Feynman; this page D10", C, 3, "The coil lies along it"),
("A Feynman diagram vertex", "Where lines meet in a diagram", "Each vertex adds a factor to the amplitude", "Counts interactions", "Feynman 1949", C, 2, "Bookkeeping object"),
("A Planck star", "A black hole's core stopped at Planck density", "Odds of its bounce time", "Stores what fell in", "Rovelli–Vidotto 2014", C, 1, "Speculative"),
("The universe's wavefunction", "One state for everything (no-boundary)", "Odds of whole histories", "Its entropy as the arrow's start", "Hartle–Hawking 1983", C, 3, "Has both; at the scale of everything"),
# ---- chance machines and information machines
("A roulette wheel", "A fast spin read in coarse slots (a tight coil read mod one turn)", "Fixed fair odds whatever the start", "The fine start's digits become the result", "Poincaré 1896; Hopf 1934", C, 4, "Literally a tight coil giving probability; odds fair, not |ψ|²"),
("A spinning coin", "A coin tossed with spin and lift", "Odds near ½ from the fast spin", "One bit per toss from fine starting detail", "Keller 1986; Diaconis 2007", C, 3, "Same as the wheel"),
("A Galton board", "Balls falling through pegs", "Binomial odds from deterministic bounces", "The left/right path is the bits", "Galton 1889", C, 3, "Odds and bits from one path"),
("A Sinai billiard", "A ball bouncing off a round obstacle", "Chaos gives an invariant measure (odds)", "Bits produced at the Kolmogorov–Sinai rate", "Sinai 1970", C, 4, "Known classically: one mechanism, both"),
("A gas molecule in a box", "One molecule among many", "Boltzmann odds", "Entropy = log of the count", "Boltzmann 1877", C, 4, "The classical original of the idea"),
("A Brownian particle", "A grain kicked by molecules", "Diffusion odds", "Entropy produced (fluctuation theorems)", "Einstein 1905; Crooks 1999", C, 4, "Odds of a path vs its reverse = e^(entropy)"),
("Maxwell's demon's trapdoor", "A door worked by knowing where molecules are", "Molecule odds", "Each bit known buys kT ln 2 of work", "Maxwell 1867; Szilard 1929", C, 3, "Trades odds and bits for energy"),
("A Szilard box", "A one-molecule engine with a partition", "Which side: ½", "One bit = kT ln 2", "Szilard 1929; Bérut et al. 2012", C, 3, "Both meet in one box"),
("A memory domain", "A magnetic patch holding one bit", "Thermal flip odds", "Wiping it costs Landauer's heat", "Landauer 1961", C, 3, "Information is physical here"),
("A Turing machine head", "The reader-writer on a tape", "Odds of its output under random programs", "Program length (algorithmic information)", "Turing; Solomonoff 1964", C, 3, "One machine gives both, but uncomputable"),
("A cellular-automaton cell", "One site of a deterministic grid rule", "Odds as ignorance of the grid", "The grid's state", "'t Hooft 2016; Wolfram", C, 3, "A level below quantum; Bell needs dodging"),
("A pseudorandom generator", "A short seed that spins out random-looking output", "Odds look fair", "Bits = seed length", "Knuth; 4.4.26 (hidden dice)", C, 2, "No reason for the square"),
("A detector grain", "A silver grain that darkens when hit", "Where grains darken follows |ψ|²", "The pattern of grains is the record", "Photographic plates; Tonomura 1989", C, 3, "Where the log is physically written"),
("A measuring pointer", "The needle of an instrument after amplification", "Pointer odds", "Its position is the record", "von Neumann 1932", C, 2, "The written end of a measurement"),
("A scattered photon", "Light that bounces off a thing and carries a copy away", "Weights survive as branch weights", "Each copy is a record", "Quantum Darwinism, Zurek 2009", C, 3, "Copies are the log's entries"),
("A thermal bath", "A big environment at temperature T", "Gibbs odds", "Takes up the entropy of wiped records", "Gibbs; Landauer", C, 3, "Payer of both (4.4.28 payer)"),
("A DNA strand", "A molecule storing genetic letters", "Mutation odds", "Four letters per base", "Biology", C, 1, "Information only, nothing basic"),
("A quasicrystal", "Ordered but never repeating atoms (Penrose tiling)", "Fixed tile frequencies", "Growing description", "Shechtman 1984; Penrose 1974", C, 2, "Like the hat tile"),
("A crystal lattice", "Atoms in a repeating grid", "Thermal odds of defects", "Defects as bits", "Solid-state physics", C, 1, "Too regular"),
("A slinky", "A coiled spring that carries waves along its coil", "Wave odds on a coil", "Turns counted", "Toy model of the coil", C, 1, "A picture of the coil, not a source"),
("A clock escapement", "The gear that turns smooth motion into ticks", "None", "Ticks as counted information", "Horology", C, 1, "Turns a coil into counts; no odds"),
("An observer's brain", "The thing that becomes aware of a result", "Odds settle at awareness", "Memory as bits", "von Neumann–Wigner", C, 1, "No mechanism, no evidence"),
("A record cell", "One cell of the log, filled toward the full mark on the records dial (k = −1)", "Chances of two independent writes compose by the law at k = −1: a + b − ab = 1 − (1−a)(1−b)", "The same law's flat coordinate −ln(1 − a) is the bits of 'not yet written'", "The law; 4.4.2.3 records dial; Hoffman log 0.1.5", C, 4, "One law gives the chance rule and the information as its flat coordinate; the rule is known math, the reading is ours; Born square not yet"),
("A Rindler horizon", "The horizon an accelerating traveller sees", "The vacuum looks thermal to them (Unruh odds)", "Entanglement across the horizon is the entropy", "Unruh 1976; Bisognano–Wichmann", C, 4, "Odds and entropy from one cut of the vacuum"),
("An interferometer", "Two arms, two paths, one meeting place", "Odds set by the phase gap between the arms' coils", "Which-path information destroys the fringes", "Mach–Zehnder; Englert 1996 (D² + V² ≤ 1)", C, 3, "Odds and bits traded in one device"),
("A branch of many worlds", "One world among many that split", "Branch weight", "Branch count", "Everett 1957", C, 2, "Brennan rejects many-worlds; kept for completeness"),
]
assert len(rows) == 100, len(rows)
with open("candidates.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["id", "noun", "what_it_is", "how_probability_comes_out", "how_information_comes_out", "link_from", "whose", "fit", "why_this_fit"])
    for i, r in enumerate(rows, 1): w.writerow([f"N{i:03d}", *r])
print(len(rows), "rows;", sum(r[5] == B for r in rows), "Brennan's")

# ---- clue scores (Dec 1, 15:42 riddle). Letters per noun, in clue order: c1 coiled or twisted, c2 extra axis where
# superposition and phase live, c3 pull toward the likely path, c4 erasing it costs energy, c5 doesn't close into a loop,
# c6 written once cell by cell never reused, c7 originates gravity, o1 has a one-way direction (open clue);
# y fits, n doesn't, ? unknown. o2 (open clue): s has a smallest size, a looks the same at every scale, ? unknown.
CL = """yyy?y???? yyy?y???? n??yyy?ys ???????y? nnn?y???s nnnnynnna n?n?yyn?? nnnyy?ny? yyy?y???? ynnynnnn?
yy??yy?y? yyn?ynnn? yynnnnnn? yynnnnnn? ynnynnnn? yyn?nnnn? yyn?nn?n? yyn??nnns ?yn??nyn? nyn??nnn?
nnyyynny? nyy?ynnn? nyy?ynny? nnn?ynnn? ynn?nnnn? ynn?nnnn? nnn?ynnn? yyy?ynnn? nnn?ynnn? nnnyynnn?
nny?ynny? nyny?nnn? nyn??nyn? yyn?ynnn? nyn?ynnn? yyy?ynnn? yyy?ynyn? nyn?ynnn? nnn?ynnn? nnn?ynnn?
yyn?ynnn? yyn?ynny? yyy?ynnn? yyn?nnnns yynn?nnn? yyn?nnnn? yynynnnn? nyy?ynnn? nyn?nnnn? yyy?ynnn?
n??yyy?ys nnn?yyyys nn??yyyys yn??nnyns yy???nyns yyy??nyns nyn??n?n? nyy??nyn? yyn?yn?n? nyn??n?n?
nnn??nyn? ynny?nny? nnnyy?yys nnnyynyy? nyn?ynyns nynyyn?n? nnn?ynyys ny??yyyys ynn?nnyns nnnnynyy?
yyy?yyny? nyn?ynnn? nnn?nnnns nyy??ny?? ynn?nnnn? ynn?ynnn? nnyyyyny? nnn?ynnn? nnyyynny? nnyyynny?
nnnyynny? nnnyynny? nnnyynny? nnnyynny? nnn?ynn?? nnn?ynny? nnyyyyny? nnnyynny? yyn?yyny? nnyyynny?
ynnyynnn? nnnnynnna nnnnynnns ynnnynnn? nnnynnny? nnnyy?ny? n??yyy?ys nynyynyy? nyy?ynnn? nynnynny?""".split()
assert len(CL) == 100 and all(len(c) == 9 for c in CL)
keys = ["c1_coiled", "c2_extra_axis", "c3_pull", "c4_erase_costs", "c5_no_loop", "c6_written_once", "c7_origin_of_gravity",
        "o1_one_way", "o2_scale"]
rs = list(csv.reader(open("candidates.csv", encoding="utf-8")))
with open("candidates.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(rs[0] + keys)
    for r, c in zip(rs[1:], CL): w.writerow(r + list(c))
print("clue columns added")

# ---- clue 8 (Dec 1, 15:43): what it gives off spreads over a surface, so its pull falls as 1/r², with GR's corrections
# up close. g = gives 1/r² and could naturally give the corrections too, y = 1/r² only, n doesn't, ? unknown.
C8 = ("?????nn??n ?nnnnnnn?n nnnngnynnn nn?nnngnny nn?nnnnnnn ?????gg??? ?gggy????? ??ggnnnnnn nnnn?nnnyn "
      "nnnnnn?gnn").replace(" ", "")
assert len(C8) == 100, len(C8)
rs = list(csv.reader(open("candidates.csv", encoding="utf-8")))
i7 = rs[0].index("c7_origin_of_gravity") + 1
with open("candidates.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(rs[0][:i7] + ["c8_inverse_square"] + rs[0][i7:])
    for r, c in zip(rs[1:], C8): w.writerow(r[:i7] + [c] + r[i7:])
print("clue 8 added")

# ---- clue 9 (Dec 1, 15:44, Brennan's): gravity is a crowd effect of many of these objects; one alone carries none.
C9Y = "N005 N019 N020 N033 N051 N052 N053 N054 N055 N063 N064 N065 N067 N068 N097".split()
C9Q = "N001 N002 N003 N004 N008 N009 N011 N017 N043 N061 N069 N071 N085 N098".split()
rs = list(csv.reader(open("candidates.csv", encoding="utf-8")))
i8 = rs[0].index("c8_inverse_square") + 1
with open("candidates.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh); w.writerow(rs[0][:i8] + ["c9_crowd_gravity"] + rs[0][i8:])
    for r in rs[1:]:
        c = "y" if r[0] in C9Y else "?" if r[0] in C9Q else "n"
        w.writerow(r[:i8] + [c] + r[i8:])
print("clue 9 added")
