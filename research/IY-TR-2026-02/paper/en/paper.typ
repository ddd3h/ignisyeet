// IY-TR-2026-02 (English): the same paper as ../ja/paper.typ, translated. The figures fig/*.pdf (the English versions of
// the Japanese figures) and the table cells of tab_results.typ were made from the launch records of CORE, which are not
// published; they are kept here as they are. Layout: iyreport.typ, with ignisyeet-logo.pdf. Compile with
//   typst compile paper.typ   (from this directory)
// With --input web=1 (HTML export for the R&D page) the masthead, the title block and the two columns are left out.
#import "iyreport.typ": iy-page, iy-front, accent, dark
#set document(title: "Validation of the Flight Simulator IgnisYeet against Launch Records of CORE", author: ("Daisuke Nishihama", "CORE"))
#set columns(gutter: 22pt)
#set text(font: ("STIX Two Text", "IPAexMincho"), size: 10pt, lang: "en", top-edge: "ascender", bottom-edge: "descender")
#let gothic = ("STIX Two Text", "Noto Sans CJK JP")   // set in bold wherever it is used
// Paragraphs are indented except the first after a heading and the text that continues a sentence after a display
// equation (#noindent there).
#set par(justify: true, first-line-indent: 1.5em, leading: 2.3pt, spacing: 2.3pt, linebreaks: "optimized")
// (only where the paragraph would be indented: the body indents only a paragraph that follows a paragraph, the appendices
// every paragraph)
#let noindent = context { let fi = par.first-line-indent; if fi.all { h(-fi.amount) } }
#show heading: set text(font: gothic, weight: "bold")
#set heading(numbering: "1.1")
#let web = sys.inputs.at("web", default: "0") == "1"
// the number of a numbered heading and a gap after it
#let headnum(it) = if it.numbering != none { counter(heading).display(it.numbering) + h(1em) }
#show heading.where(level: 1): it => if web { block(above: 18pt, below: 8pt, sticky: true, text(size: 10.5pt, it)) } else {
  block(above: 18pt, below: 7pt, sticky: true, text(size: 10.6pt, fill: accent, tracking: 1.4pt, upper(headnum(it) + it.body))) }
#show heading.where(level: 2): it => if web { block(above: 13pt, below: 7pt, sticky: true, text(size: 9.5pt, it)) } else {
  block(above: 10pt, below: 4pt, sticky: true, text(size: 10pt, headnum(it) + it.body)) }
#show math.equation: set text(font: ("STIX Two Math", "IPAexMincho"))
// MathML has no overline; the HTML export writes it as an accent (the same bar over the symbol)
#show math.overline: it => if sys.inputs.at("web", default: "0") == "1" { math.accent(it.body, "\u{203E}") } else { it }
#set math.equation(numbering: "(1)")
#show figure.where(kind: image): set figure(supplement: [Figure])
#show figure.where(kind: table): set figure(supplement: [Table])
#show figure: set block(above: 10pt, below: 10pt)
#set place(clearance: 12pt)
#set figure.caption(separator: [ ])
#show figure.caption: set text(size: 8.8pt)
#show figure.caption: it => if sys.inputs.at("web", default: "0") == "1" { html.elem("figcaption")[#strong[#it.supplement #context it.counter.display(it.numbering).]#it.separator#it.body] } else { align(left)[#text(font: gothic, weight: "bold", fill: accent)[#it.supplement #context it.counter.display(it.numbering).]#h(0.6em)#it.body] }
#show figure.caption: set par(justify: true, first-line-indent: 0pt)
#show figure.where(kind: table): set figure.caption(position: top)
// Everything that links somewhere (references to figures, tables and equations, citations, URLs and DOIs) in one blue
#let linkblue = accent
// a section number that links to its heading (computed, so it stays right when sections move)
#let secref(l) = context { let h = query(l).first(); link(l, numbering(h.numbering, ..counter(heading).at(l))) }
// a reference to a figure, a table or an equation: the name in black, only the number a (blue) link
#show ref: it => {
  let el = it.element
  if el != none and el.func() == figure {
    [#el.supplement~#link(el.location(), text(fill: linkblue, numbering(el.numbering, ..el.counter.at(el.location()))))]
  } else if el != none and el.func() == math.equation {
    [Eq.~#link(el.location(), text(fill: linkblue, numbering(el.numbering, ..counter(math.equation).at(el.location()))))]
  } else { set text(fill: linkblue); it }
}
// a citation in author-year form as in ApJ (apj-linked.csl): the parentheses in black, "Author Year" a blue link to the entry;
// a narrative citation is written #citet(<key>), which gives "Roe (1981)" with the author and the year as links
#let incite = state("incite", false)
#show cite: it => context { if incite.get() or it.form not in ("normal", "year") { text(fill: linkblue, it) } else [(#text(fill: linkblue, it))] }
// several works in one pair of parentheses, separated by semicolons as in ApJ: #cites(<a>, <b>)
#let cites(..ks) = { incite.update(true); [(#ks.pos().map(k => cite(k)).join("; "))]; incite.update(false) }
// a narrative citation "Author (Year)": the author and the year are links, the parentheses black
#let citet(k) = [#cite(k, form: "author") #cite(k, form: "year")]
#show link: set text(fill: linkblue)
#let qa = sys.inputs.at("qa", default: "0") == "1"
#show: it => if web { it } else { iy-page(kind: "Technical report", date: "December 2026", report-id: "IY-TR-2026-02",
  short-title: [Validation of IgnisYeet against launch records of CORE], notice: [© 2026 Daisuke Nishihama and CORE.], it) }
// the gap between table notes: the HTML export drops h(), so the web gets a space
#let notegap = if web [ ] else { h(0.8em) }
#let twocol(body) = if web { body } else { columns(2, body) }
#show image: it => if qa { hide(it) } else { it }
#set place(clearance: 1.1em)
#set figure(gap: 0.6em)
#set table(inset: (x: 3pt, y: 2.2pt))
#show table: set text(size: 8pt)
#show table.cell.where(y: 0): set text(font: gothic, weight: "bold")
#show table: set par(justify: false, first-line-indent: 0pt)
#import "tab_results.typ": results_cells
#let rule = table.hline(stroke: 0.8pt + dark)
#let mid = table.hline(stroke: 0.45pt + dark)

#let abstract = [The flight simulator IgnisYeet had so far been checked against aeroballistic range tests and against other simulators, but never against actual launches. In this study we compare the apogees computed by IgnisYeet with the measured apogees of six past launches of the student rocket club CORE for which the shape of the rocket, the thrust and the measured altitude are all available. The aerodynamics were computed with four methods: the Barrowman method, a panel method, Euler CFD and RANS CFD. For the four rockets other than the two that used the commercial small hybrid motor HyperTEK, the apogee error was about 4~%. For the five rockets for which the range due to the input parameters could be obtained, the differences in apogee between the aerodynamic methods were smaller than those due to errors in input parameters such as thrust and wind, and the Barrowman and panel methods, whose runs take less than a second to a few tens of seconds, give apogees comparable to CFD. For the two HyperTEK rockets, all four methods gave apogees 31–34~% too high. Of these, CANVAS, the rocket with the most records, pitched over strongly right after rail exit and flew at a slant. When the actual flight path, including the pitch-over, was reconstructed from the gyro and accelerometer records of the rocket, its apogee agreed with the measurement. For the three rockets whose landing points were recorded, the landing points estimated from the landing dispersion were within 0.5~km of the actual ones, so landing points can also be estimated accurately. Furthermore, compared with FROGS, the flight simulator that CORE has used so far, the accuracy was equivalent. In addition, IgnisYeet has features useful for rocket design: it computes the aerodynamic coefficients from the shape of the rocket in a short time and warns about rockets that are sensitive to disturbances.]
#if web [
  #heading(numbering: none, outlined: false)[Abstract] <sec-abstract>
  #abstract
] else [
#iy-front(
  title: [Validation of the Flight Simulator IgnisYeet against Launch Records of CORE],
  authors: [Daisuke Nishihama#text(fill: accent, super[\*]) and CORE],
  contact: ([#text(fill: accent)[\*]~Correspondence to: #link("mailto:daisukenishihama63@gmail.com")[daisukenishihama63\@gmail.com]], link("https://github.com/ddd3h/ignisyeet")),
  abstract: abstract,
  keywords: ("flight simulation", "aerodynamic prediction", "computational fluid dynamics", "student rockets", "validation"),
)
]

#twocol[
= Introduction
In rocket launches, the apogee and the stability are predicted with a flight simulator, and the predictions are used to plan the recovery and in the safety review of the launch. Widely used simulators include OpenRocket #cite(<niskanen>) and RocketPy #cite(<ceotto2021rocketpy>). IgnisYeet is a simulator that derives the aerodynamics from the shape of the rocket and computes its six-degree-of-freedom flight #cite(<etkin>)\; for the aerodynamics it has four methods, from fast theoretical formulas to CFD.

The aerodynamics of IgnisYeet have so far been checked against aeroballistic range tests of the Basic Finner #cite(<dupuis1997basicfinner>) and against existing simulators. How well a simulator reproduces real phenomena, however, has to be established by comparison with measurements #cite(<oberkampf2010>). IgnisYeet has never been compared with actual launches. It was therefore not known how far its apogee is off when it is used to design student rockets, or whether the time-consuming CFD is needed at all.

In this study we therefore use past launch records of the student rocket club Challengers of Rocket Engineering (CORE) and compare the apogees computed by IgnisYeet with the measured ones. We examine the size of the apogee error and compare the results of the aerodynamic methods with one another.

= Method
#ref(<fig-flow>) shows the method of comparison. From the records of CORE we build the shape of the rocket, the thrust and the launch conditions, compute the apogee with IgnisYeet (version 0.5.0), and compare it with the measured apogee obtained from the pressure in the flight log of the same launch.

#figure(image("fig/g01_flow.pdf", width: 100%), caption: [Method of comparison. Input parameters built from the records of CORE are given to IgnisYeet to compute the apogee, which is compared with the measured apogee obtained from the pressure in the flight log.], placement: top, scope: "parent") <fig-flow>

== Rockets
Of the launches of CORE from 2016 to 2024, we used the six rockets for which the shape, the thrust record and the measured altitude are all available. #ref(<tab-rockets>) lists the launch, motor, thrust record and measured apogee of each rocket, and #ref(<fig-shapes>) shows their shapes. The overall lengths are 1.4–2.5~m and the measured apogees about 190–1290~m. The thrust of three rockets is the record of a static firing; that of the other three is the in-flight thrust derived from the onboard accelerometer (Appendix #link(<app-a4>)[A.4]). The error of the measured values differs from rocket to rocket (Section #secref(<sec-limits>)).

#figure(
  table(columns: (auto, auto, auto, 1fr, auto), align: (left, left, left, left, right), stroke: none, inset: (x: 2.2pt, y: 2.6pt),
    rule,
    table.header([Rocket], [Launch], [Motor], [Thrust record], [Measured [m]]),
    mid,
    [Chisha], [2023-08], [LIATRIS.parsley], [static firing], [1178#super[a]],
    [Croffle], [2024-03], [Luciferia.waffle], [static firing], [589.8–595.1],
    [Hibari 1], [2021-03], [LIATRIS.castella], [static firing], [549.0–558.7#super[b]],
    [Violet], [2022-11], [HyperTEK J250], [in flight], [207.7–209.0],
    [CANVAS], [2022-03], [HyperTEK J250], [in flight], [189.5–191.7],
    [Project-e], [2022-08], [LIATRIS.musica], [in flight], [1274–1292],
    rule,
    table.cell(colspan: 5, inset: (x: 3pt, top: 3pt))[#set text(size: 7.2pt); #super[a] Value reported by the club.#notegap#super[b] Provisional value 554.8~m.#(notegap)Japanese names: Chisha 萵苣, Croffle くろっふる, Hibari 1 ひばり1.]),
  caption: [The six rockets. The thrust record is either the record of a static firing or derived from the onboard accelerometer in flight. The measured value is the apogee recomputed from the pressure in the flight log with the temperature of the day.],
  placement: top,
) <tab-rockets>

#figure(image("fig/g02_shapes.pdf", width: 100%), caption: [Shapes of the six rockets (same scale), as extracted by IgnisYeet from the shapes built from the spec sheets and drawings. The overall length and the diameter are given.], placement: top) <fig-shapes>

== Computation
The aerodynamics were computed with four methods. #ref(<tab-methods>) shows what each method solves and its computing time. The Barrowman and panel methods run quickly on a single PC: one run from the aerodynamic table to the flight took 0.1~s and 8~s for Croffle. The Euler and RANS flows were computed with SU2 8.3.0 #cite(<su2>), and the meshes were generated with Gmsh 4.15.2 #cite(<gmsh>). The convective terms use the approximate Riemann solver of #citet(<roe>), the second-order extrapolation uses the limiter of #citet(<venkat>), and the RANS turbulence model is the Spalart–Allmaras model #cite(<spalart1992>). CFD ran on a computing cluster and took 0.5–8 hours for the coefficient table of one rocket.

The computations are based on the conditions known before the launch (mass, launch elevation and the planned wind of the organiser), which we call the baseline conditions. The baseline conditions of each rocket are given in Appendix #link(<app-b>)[B].

#figure(
  table(columns: (auto, 1fr, 28%), align: (left, left, left), stroke: none,
    rule,
    table.header([Method], [What is solved], [Computing time]),
    mid,
    [Barrowman], [Sum of theoretical formulas for the nose, body and fins #cite(<barrowman>)\; drag from empirical formulas #cite(<hoerner>)], [under 1 s],
    [Panel], [Divides the surface into small panels and solves inviscid flow #cites(<hesssmith>, <katz>)\; friction and the like from empirical formulas], [a few seconds to a few tens of seconds],
    [Euler CFD], [Divides the space into a mesh and solves inviscid compressible flow; friction and base from empirical formulas], [about 0.5–4 h (36–128 cores)],
    [RANS CFD], [Includes viscosity and turbulence (turbulence model) and resolves the boundary layer near the wall; base from empirical formulas], [about 1–8 h (64 cores)],
    rule),
  caption: [The four aerodynamic methods. All six rockets were computed with all four methods. Computing time: for Barrowman and the panel method, one run from the aerodynamic table to the flight (one PC); for CFD, the time to build the coefficient table of one rocket (computing cluster).],
  placement: top,
) <tab-methods>

== Measured apogee
The measured apogee was recomputed from the pressure in the flight log with the temperature of the day (Appendix #link(<app-a3>)[A.3]). Most data loggers derive the altitude from the temperature of the board or from the standard atmosphere #cite(<us76>), so the logged altitude differs from the actual one. For example, the logged altitude of Project-e was 5–7~% higher than the recomputed value.

== Evaluation
The difference between simulation and measurement is expressed as
$ "deviation" = h_"sim" / h_"meas" - 1 $ <eq-ratio>
#noindent When the measurement is a range, the deviation is computed at both ends and given as a range (Appendix #link(<app-a1>)[A.1]).

IgnisYeet marks flights that it judges statically unstable, and flights that use CFD results that did not converge, as unusable as predictions (exit code 3; Appendices #link(<app-a2>)[A.2] and #link(<app-a5>)[A.5]). In this paper these results are reference only and are left out of the evaluation of the accuracy. To avoid fitting explanations to the results, the causes of the errors were examined only after the hypotheses and the criteria for judging them had been fixed, that is, pre-registered #cite(<nosek2018>).

= Results <sec-results>
== Error of about 4~% for the four rockets other than the two HyperTEK rockets
#ref(<fig-summary>) shows the deviation of each rocket under the baseline conditions (values in Appendix #link(<app-b>)[B]). Violet and CANVAS, which used the commercial small hybrid motor HyperTEK (J250), deviated strongly for another reason (Section #secref(<sec-hypertek>)), so we first look at the remaining four rockets. For the 15 results of these four rockets, leaving out the reference-only ones, the absolute error is 3.7~±~2.6~% (median ± standard deviation, Appendix #link(<app-a1>)[A.1]), and the largest is 8~%. #ref(<fig-error>) shows the errors of these 15 results, signed (a) and absolute (b). A normal distribution fitted to the signed errors has a mean of −0.9~% and a standard deviation of 4.6~%, and the median is +0.1~%. Croffle comes out high and Hibari 1 low; the offsets of the individual rockets cancel, so there is no overall bias in either direction.

However, the Barrowman method placed the centre of pressure of Chisha too far forward because of its narrow aft housing, and judged the rocket statically unstable. Its apogee therefore reached only a third of the measurement (−68~%). IgnisYeet returns exit 3 for this result, so the user does not take it as a prediction. The panel method and Euler CFD judged the same rocket stable, and their apogees deviated from the measurement by −5 to +1~%.

#figure(image("fig/g03_summary.pdf", width: 100%), caption: [Deviation of each rocket under the baseline conditions. The symbols denote the methods (● Barrowman, ■ panel, ▲ Euler, ◆ RANS); open symbols are exit 3 (reference). The grey bands are the measured ranges, the dotted lines ±10~%. For CANVAS, ×, + and ∗ are apogees derived from the records: ① and ② integrate the gyro and accelerometer records with two calibrations of the accelerometer, and ③ is the IgnisYeet computation in which only the flight-path elevation at burnout is matched to the record.], placement: top, scope: "parent") <fig-summary>

#figure(image("fig/g15_error.pdf", width: 100%), placement: top, caption: [Errors of the 15 results of the four rockets other than the two HyperTEK rockets (relative to the centre of the measured range, Appendix #link(<app-a1>)[A.1]). (a) Signed. The bars stack the numbers of results of the rockets, the curve is the fitted normal distribution (mean −0.9~%, standard deviation 4.6~%, unbiased estimate of the standard deviation), and the dashed line is the median. (b) Absolute. The curve is the distribution of the absolute value derived from the normal distribution of (a); the dashed line and the grey band are the median and ± one standard deviation.]) <fig-error>

== The differences between the aerodynamic methods are smaller than the input parameter errors <sec-inputs>
#ref(<fig-spread>) shows, side by side, the range of the apogee due to the aerodynamic methods and the range due to input parameters such as the reading of the thrust, the wind and the mass (Appendix #link(<app-a1>)[A.1]). The range due to the methods is 1–6~%. For Chisha, which has no thrust-stand record, the range due to the input parameters cannot be fully obtained. For the remaining five rockets, the range due to the input parameters (8–29~%) is the larger. For instance, the thrust-stand records keep an offset after burnout (Appendix #link(<app-c1>)[C.1]), and how it is read alone changes the deviation of Hibari 1 between −16 and +15~%. For Project-e the apogee varies between 910 and 1370~m over the plausible range of the wind, far more than the difference between the four methods (2~%).

In other words, for the five rockets for which the range due to the input parameters could be obtained, switching the aerodynamic method to CFD changes the apogee by less than the range of the input parameter errors. The axial-force coefficient differs by 10–34~% between the methods (Appendix #link(<app-c2>)[C.2]), but the apogee only by a few per cent.

#figure(image("fig/g06_spread.pdf", width: 100%), placement: top, caption: [Range of the apogee due to the aerodynamic methods (filled) and due to the input parameters (hatched, panel method), both relative to the centre of the measured range (Appendix #link(<app-a1>)[A.1]). For Chisha the range due to the input parameters covers only the difference between the drawings and the CAD; the reading of the thrust is not included (there is no thrust-stand record to base it on).]) <fig-spread>

== The deviation of the two HyperTEK rockets is likely due to a pitch-over <sec-hypertek>
For both HyperTEK rockets, all four methods alike gave apogees 31–34~% too high. If the differences between the methods were the cause, the deviation would vary from method to method. We therefore examined the motion of the rocket in flight with CANVAS, the rocket with the most records. #ref(<fig-canvas>) compares the height, the elevation of the body axis and the elevation of the flight path of CANVAS between the records and the IgnisYeet computation. Right after rail exit the body axis of CANVAS pitched down, and its elevation fell from 80° to 43° (#ref(<fig-canvas>)\(b)). Because the thrust acts along the body axis, the flight direction also tilted towards the horizontal. At burnout the flight-path elevation was 52°, much lower than the 77–80° of the computation. A rocket that flies at a slant has less vertical speed, so its apogee is lower. The pitch-over was also confirmed by the motion of the sun in the nose camera and by the footage of the ground camera.

Integrating the gyro and accelerometer records to obtain the actual flight path, including the pitch-over, gives apogees of −6 to +4~% from the measurement with the two calibrations of the accelerometer, which bracket the measurement (① and ② in #ref(<fig-summary>)). The main cause of the deviation of CANVAS is therefore this pitch-over. Adding to the computation a lateral moment that acts only during burning gives apogees of +3 to +7~% from the measurement (Appendix #link(<app-c3>)[C.3]).

Violet has no gyro, so its pitch-over cannot be confirmed directly. However, its lateral acceleration during the coast was more than 20 times that of the computation: the rocket was oscillating strongly. Adding a moment of the same size as for CANVAS roughly halves the deviation (+15 to +18~%). The records of Violet are consistent with a pitch-over as the main cause. From the above, the main cause of the deviation of the two HyperTEK rockets is likely that an in-flight disturbance made the rockets pitch over and fly at a slant.

#figure(image("fig/g08_canvas.pdf", width: 100%), placement: top, caption: [Records of CANVAS and the IgnisYeet computation. (a) Height. The thin solid line and the grey band are the height derived from the barometer (the band is the range from two estimates of the temperature of the day). (b) Elevation of the body axis (solid) and of the flight path (dashed). Black: records (integration of the gyro and accelerometer); blue: IgnisYeet computation (Barrowman, no pitch-over, wind of the day).]) <fig-canvas>

= Discussion
== Accuracy and speed for design
The error of about 4~% for the four rockets is comparable to or smaller than the range of the apogee due to the input parameter errors (8–29~%). The differences between the methods are smaller still, so the accuracy of the predictions of IgnisYeet is likely limited mainly not by the aerodynamic computation but by input parameters such as thrust, wind and mass. For design computations, the Barrowman or panel method, whose runs take less than a second to a few tens of seconds, is therefore sufficient. Before turning to CFD, it is also worth checking the zero of the thrust stand, the mass on the day and the wind.

However, for a rocket with an abrupt aft step such as Chisha, the Barrowman method alone, unlike the other three methods, judges the rocket statically unstable. For such rockets the panel method should be used, with CFD as a check when the shape is unusual.

== Rockets with a slow rail exit are sensitive to disturbances <sec-sensitive>
All six rockets leave the rail slowly, at 18–22~m/s. #ref(<fig-sens>) shows the change in apogee when the thrust axis is tilted by 0.5°. For the six rockets the apogee changes by up to 7–86~%, far more than the 5~% of the sample rocket, which leaves the rail at 46~m/s. Even for such rockets the prediction agrees if the actual disturbance is small; the four rockets that agreed are examples, and for the two HyperTEK rockets a large disturbance appears to have come on top of this sensitivity.

Predictions for rockets with a slow rail exit therefore need a margin for disturbances, separate from the input parameters. IgnisYeet computes this sensitivity for each flight and warns when the change in apogee exceeds 10~% (Appendix #link(<app-a6>)[A.6]).

#figure(image("fig/g12_sens.pdf", width: 100%), placement: top, caption: [Change in apogee when the thrust axis is tilted by 0.5° (the largest of four directions, Appendix #link(<app-a6>)[A.6]) against the rail exit speed. Open symbol: the IgnisYeet sample rocket; dashed line: the warning threshold of 10~%. This compares computations with each other, not with measurements.]) <fig-sens>

== Landing points can be estimated within 0.5~km
IgnisYeet estimates not only the apogee but also the landing point accurately. #ref(<fig-landing>) shows the landing points estimated by IgnisYeet and the actual landing points, as east and north from the launch site. For CANVAS, Violet and Hibari 1, whose landing points were recorded, the landing points estimated from the landing dispersion (the mean landing point of a Monte Carlo analysis #cite(<metropolis>)) were within 0.5~km of the actual ones (Appendix A.7): 140–210~m for CANVAS and Violet, which descended under parachute, and 450–490~m for Hibari 1, which fell ballistically. The computations are the flights with the wind of the day, with the descent matched to what actually happened.

The estimates of the different aerodynamic methods differ by 20–40~m, much less than the estimation error. For landing points, as for apogees, the fast Barrowman or panel method is therefore sufficient. The remaining error may be attributed to in-flight motion such as the pitch-over and to the wind. For example, the landing point of CANVAS lies east of the estimate, which agrees with the direction in which the records show the rocket flying tilted (Section #secref(<sec-hypertek>)).

The only record for Croffle is a mark on the sea seen from a boat, and what it indicates is unknown. The launch azimuth of the computation also differs between the documents and the GNSS track, so Croffle is not compared (it is shown for reference in #ref(<fig-landing>)).

#figure(image("fig/g13_landing.pdf", width: 100%), placement: top, scope: "parent", caption: [Estimated and actual landing points (east and north from the launch site). The symbols are the landing points estimated with each method (mean of 1000 Monte Carlo samples), the ellipses their 3σ ellipses, the thin grey rings the landing points for each wind speed of 1–7~m/s (panel method), and the dotted circle is 0.5~km around the actual landing point. CANVAS and Violet descended under parachute, Hibari 1 and Croffle fell ballistically. The landing point of Croffle is a mark on the sea seen from a boat and is shown for reference.]) <fig-landing>

== Accuracy equivalent to FROGS <sec-frogs>
CORE has so far predicted apogees and landing dispersions with its own flight simulator FROGS and used them in the reviews of its launches. Whether IgnisYeet can take on the same role was checked against the values of FROGS in the review documents and reports of CORE. #ref(<fig-frogs>) compares the two tools: (a) the deviation of the apogee of two rockets and (b) the rings of the ballistic landing points of Violet.

First, for Violet, IgnisYeet was run with the same thrust record, mass, launch elevation and wind as FROGS, and its results were compared with those of FROGS. The rings of the ballistic landing points nearly overlapped those of FROGS at every wind speed from 1 to 8~m/s (#ref(<fig-frogs>)\(b)). The centres of the rings differ by 31–37~m and their sizes by about 10~%. The apogee of IgnisYeet was 4–9~% higher than that of FROGS.

Next, IgnisYeet was run with the same launch elevation, wind and source of the thrust as the pre-flight predictions of FROGS, and the apogees of the two tools were compared with the measurements. For Chisha IgnisYeet was closer to the measurement than FROGS, and for Croffle the two were similar (#ref(<fig-frogs>)\(a)). For both rockets the value of FROGS lies within, or at the edge of, the range IgnisYeet gives when input parameters such as the reading of the thrust and the wind are varied. The differences between the two tools were within the input parameter errors. Violet was left out of the comparison with the measurement, because its measured apogee appears to have been lowered by the in-flight disturbance of Section #secref(<sec-hypertek>).

Within the range compared, IgnisYeet therefore has an accuracy equivalent to FROGS, and replacing FROGS by IgnisYeet is not expected to degrade the accuracy of the predictions. In addition, IgnisYeet has features useful for rocket design: it computes the aerodynamic coefficients from the shape of the rocket and warns about rockets that are sensitive to disturbances (Appendix #link(<app-a6>)[A.6]).

#figure(image("fig/g14_frogs.pdf", width: 100%), placement: top, scope: "parent", caption: [Comparison of IgnisYeet and FROGS of CORE. (a) Deviation of the apogee (relative to the centre of the measured range). Violet is left out because its measured apogee appears to have been lowered by an in-flight disturbance. Grey bands: range of IgnisYeet (panel method) when input parameters such as the reading of the thrust, the wind and the mass are varied (the range due to the input parameters of Appendix #link(<app-a1>)[A.1]; for Chisha it includes the reading of the end of the thrust curve); line and ■: IgnisYeet run with the same launch elevation, wind and source of the thrust as FROGS (range of the methods with exit 0, and the panel method); ◇: the pre-flight prediction of FROGS. (b) Rings of the ballistic landing points of Violet (launch elevation 78°, wind speed 1–8~m/s, east and north from the launch site). Solid: FROGS (read from a figure of CORE); dashed: IgnisYeet (panel method) with the same thrust, mass, launch elevation and wind.]) <fig-frogs>

== Limitations <sec-limits>
These results are indications based on one flight of each of six rockets, and input parameters such as the wind and the launch elevation also have errors. The error of about 4~% for four rockets therefore does not guarantee this accuracy for every rocket. The measured value of Chisha is the value reported by the club, from an unknown sensor, and that of Hibari 1 is a provisional value determined by reconciling two barometers. That CANVAS pitched over was confirmed in the records, but why it did is not known; a force pushing the rocket sideways during burning explains the records well. The pitch-over of Violet has not been confirmed. Of the landing points, that of Violet is the recovery point in the report, and for Hibari 1 the splash-down point of the lower part of the rocket was compared with the ballistic fall of the whole rocket. Moreover, the spread of the landing dispersion (3σ ellipse) obtained with the default variations of the tool was narrower than the estimation error and did not contain the actual landing points. When planning safety zones, an error of about 0.5~km around the estimated landing point should be allowed for.

= Conclusions
We compared the apogees computed by IgnisYeet with the measurements of six launches from the records of CORE. The conclusions are as follows.
+ For the four rockets other than the two HyperTEK rockets, the apogee error was about 4~% (median of the absolute value 3.7~%, standard deviation 2.6~%).
+ For the three rockets whose landing points were recorded, the estimated landing points were within 0.5~km of the actual ones.
+ For the five rockets for which the range due to the input parameters could be obtained, the differences between the aerodynamic methods (1–5~%) are smaller than the input parameter errors (8–29~%). The Barrowman and panel methods, whose runs take less than a second to a few tens of seconds, give apogees comparable to CFD and can be used for design.
+ The two HyperTEK rockets came out 31–34~% high. CANVAS pitched over right after rail exit and flew at a slant, and the apogee of the actual flight path derived from the records agreed with the measurement. This pitch-over was the main cause of the deviation. The records of Violet, which used the same motor, are consistent with this.
+ Run with the same thrust, mass, launch elevation and wind as FROGS of CORE, IgnisYeet gave rings of the landing dispersion that overlapped those of FROGS, with centres 31–37~m apart. For Chisha and Croffle, the differences in the agreement with the measurement were within the input parameter errors, and IgnisYeet gives results equivalent to FROGS.

]

#[
  #set math.equation(numbering: n => "(A" + str(n) + ")")
  #counter(math.equation).update(0)
  #set par(first-line-indent: (amount: 1em, all: true))
  #heading(numbering: none)[Appendix A. Equations and definitions] <app-a>
  This appendix defines in equations the quantities that the main text describes only in words. All follow the definitions used by the analyses that produced the numbers of the main text and by the checks of the tool.

  #heading(level: 2, numbering: none)[A.1. Deviation and ranges] <app-a1>
  The deviation (Eq. #link(<eq-ratio>)[(1)]) is computed at both ends of the measured range $[h_"lo", h_"hi"]$, and the range from $h_"sim" \/ h_"hi" - 1$ to $h_"sim" \/ h_"lo" - 1$ is given. #ref(<fig-summary>) and #ref(<fig-spread>) give values relative to the centre of the range, $h_"mid" = (h_"lo" + h_"hi") \/ 2$. The two ranges of #ref(<fig-spread>) are
  $ W_"method" = (max_(i in cal(M)) h_i - min_(i in cal(M)) h_i) / h_"mid", quad W_"input" = (max_(i in cal(C)) h_i - min_(i in cal(C)) h_i) / h_"mid" $
  #noindent where $cal(M)$ is the set of the apogees of the methods with exit 0 under the baseline conditions (for Chisha, the panel method and the two Euler tables), and $cal(C)$ the set of the apogees of the rows computed with the panel method that have exit 0 and are of the kind prediction, thrust from flight or thrust reading. The error is given as the median ± standard deviation of $abs(e_i)$ ($e_i = h_i \/ h_"mid" - 1$). It is an indication obtained from the 15 results with exit 0 under the baseline conditions of the four rockets other than the two HyperTEK rockets, not a confidence interval.

  #heading(level: 2, numbering: none)[A.2. Aerodynamic coefficients] <app-a2>
  With the diameter of the rocket (reference length) $d$, the reference area $S = pi d^2 \/ 4$ and the dynamic pressure $q = rho V^2 \/ 2$, the coefficients are defined from the axial force $A$ (positive rearwards), the normal force $N$ (positive at a positive angle of attack) and the pitching moment about the nose tip $M_"n"$ (positive nose-up) as
  $ C_A = A / (q S), quad C_N = N / (q S), quad C_m = M_"n" / (q S d) $
  #noindent and the centre of pressure, measured rearwards from the nose tip, is $x_"cp" = - C_m d \/ C_N$ (for $C_N != 0$). The normal-force slope of #ref(<fig-coeffs>) is the secant at 4° angle of attack, and the static margin is obtained from the centre of pressure at 4° and the centre of gravity at launch $x_"cg"$:
  $ C_(N alpha) = (C_N (4°)) / (4 pi \/ 180), quad "static margin" = (x_"cp" (4°) - x_"cg") / d $
  #noindent If the static margin becomes negative during the flight, IgnisYeet judges the rocket statically unstable (exit 3). The $C_A$ of a CFD table is the axial force on the CFD walls plus, from empirical formulas, the terms that CFD does not compute (friction, base drag and the like for Euler; base drag and the like for RANS). Tables that solve both positive and negative angles of attack use, for $alpha > 0$,
  $ C_N^"table" (alpha) = (C_N (alpha) - C_N (-alpha)) / 2, quad C_A^"table" (alpha) = (C_A (alpha) + C_A (-alpha)) / 2 $
  #noindent ($C_m$ like $C_N$), and at zero angle of attack only $C_A$. The $M$ of #link(<app-a5>)[A.5] is the moment divided by $q S$, $M = - M_"n" \/ (q S) = - C_m d = C_N x_"cp"$ (in m).

  #heading(level: 2, numbering: none)[A.3. Measured apogee] <app-a3>
  The apogee $Delta h$ was obtained from the pressure at the launch site $p_0$ and at apogee $p_1$ with the hydrostatic equation of an atmosphere whose temperature decreases with height at a constant rate $Gamma$ #cite(<wallacehobbs>). For Project-e, Violet and CANVAS, with the mean virtual temperature of the layer $overline(T)_"v"$ (approximated by the mean over height),
  $ Delta h = R_"d" / g_0 overline(T)_"v" ln (p_0 / p_1) $
  $ overline(T)_"v" = overline(T) (1 + 0.61 dot (0.622 e) / overline(p)), quad overline(T) = T_0 - (Gamma Delta h) / 2, quad e = phi dot 6.1078 times 10^((7.5 t) \/ (t + 237.3)) "hPa" $
  #noindent which was solved iteratively. $T_0$ and $overline(T)$ are temperatures in K ($T_0$ at the ground), $t$ is $overline(T)$ in °C, $phi$ is the relative humidity (0 to 1), and the saturation vapour pressure follows #citet(<tetens>). $overline(p) = (p_0 + p_1) \/ 2$ and $e$ are in hPa, $R_"d" = 287.05$ J/(kg K) and $g_0 = 9.80665$ m/s². The measured ranges of these rockets come from two estimates of the temperature of the day (the ERA5 reanalysis #cite(<era5>) and the forecast). For Croffle, the upper bound is the apogee of a parabola fitted to the logged altitude (standard-atmosphere formula), and the lower bound is that value corrected with the temperature of the day (without humidity, $e = 0$). For Hibari 1,
  $ Delta h = T_0 / Gamma [1 - (p_1 / p_0)^(R_"d" Gamma \/ g_0)] $
  #noindent was used, with the ground temperature in the range 283.15–288.15~K. For Chisha the value reported by the club is used.

  #heading(level: 2, numbering: none)[A.4. In-flight thrust] <app-a4>
  From the axial reading of the accelerometer (specific force) $a$, the thrust $F$ was obtained as
  $ F(t) = m(t) a(t) + D(t), quad m(t) = m_0 - m_"p" I(t) / I_"tot" $
  #noindent where $a$ and $F$ are positive forwards along the body axis and $D$ is the magnitude of the axial component of the drag. The accelerometer does not sense gravity, so the equation has no gravity term. $I(t) = integral_0^t F dif t'$ is the impulse, $I_"tot"$ its total and $m_0$ the mass at launch; the propellant is assumed to decrease in proportion to the impulse. The propellant mass $m_"p"$ is $m_"p" = I_"tot" \/ (I_"sp" g_0)$ from the specific impulse $I_"sp"$ for CANVAS and Project-e, and the value of the motor for Violet. $F$ and $m$ were solved iteratively. $D$ was obtained as $D = q S C_A$ with the axial-force coefficient of each method for Violet and CANVAS, and from an assumed drag area for Project-e. The reading $r$ of CANVAS was calibrated in two ways from its mean at rest (on the launcher):
  $ a = r - (overline(r)_0 - g cos epsilon) quad "(offset)", quad a = (r g) / abs(overline(bold(r))_0) quad "(scale)" $
  #noindent where $overline(r)_0$ is the mean axial reading, $abs(overline(bold(r))_0)$ the magnitude of the mean of the readings of the three axes, $epsilon$ the inclination of the rail from the vertical, and $g = 9.797$ m/s² the gravitational acceleration at the launch site.

  #heading(level: 2, numbering: none)[A.5. Convergence criteria of CFD] <app-a5>
  Let $ell_k (n)$ be the common logarithm of the residual of equation $k$ (density, momentum, energy, turbulence) as a function of the iteration $n$, and $P_k$ its maximum in a computation started from uniform flow (for a re-solved case, the maximum of the original computation). With the last iteration $n_"e"$,
  $ Delta ell_k = P_k - max_(n_"e" - 19 <= n <= n_"e") ell_k (n) $
  #noindent the residual has dropped enough if this is at least 3 for the density and at least 2 for the other equations. For a coefficient $Q$, over a window of the last $N_"w"$ iterations (60 for Euler, 200 for RANS),
  $ s_1 = (max Q - min Q) / 2, quad s_2 = abs(overline(Q)_"second" - overline(Q)_"first"), quad s_3 = abs(b) n_"h" $
  #noindent are computed. $overline(Q)_"first"$ and $overline(Q)_"second"$ are the means of the first and second halves of the window, $b$ is the least-squares slope (per iteration), and $s_2$ and $s_3$ count only when $abs(b)$ exceeds twice its standard error. The number of iterations $n_"h"$ allowed for the remaining change is the time constant $1 \/ (r ln 10)$ of the slowest residual still dropping ($r$: orders of magnitude per iteration), and at most $2 N_"w"$ once none drops any more. If $s_1$, $s_2$ and $s_3$ are all at most the tolerance $tau_Q = eta Q_"ref"$, the coefficient is constant. For the force coefficients $eta = 0.005$ and $Q_"ref" = max(abs(overline(C)_A), abs(overline(C)_N))$ (means over the window); for the centre of pressure $eta = 0.002$ and $Q_"ref" = L$ (length of the rocket). When the normal force is small and the centre of pressure is not determined, the moment coefficient is judged with $eta = 0.005$ and the $Q_"ref"$ of the forces multiplied by $L \/ d$. A case is converged when its residuals have dropped enough and all its coefficients are constant.

  When a RANS case at zero angle of attack started from uniform flow stalls, it is solved again from the solution of a converged neighbouring case at the same Mach number. The new solution is accepted if it converges and its difference $Delta$ from the stalled result is within the following; $tau_F$ is computed with the $C_A$ and $C_N$ of the stalled result.
  $ abs(Delta C_A), abs(Delta C_N) <= tau_F = 0.005 max(abs(C_A), abs(C_N)) + 10^(-5), quad abs(Delta x_"cp") <= 0.002 L $
  #noindent When the normal force is small, $abs(Delta M) <= tau_F L$ replaces the condition on the centre of pressure. For the zero-angle case of a table that solves both positive and negative angles, the tolerances of the normal force and the moment are set from the values of the case at the smallest positive angle $alpha_1$ at the same Mach number ($Q_"ref" (alpha_1)$ is its $max(abs(C_A), abs(C_N))$):
  $ abs(Delta C_N) <= 0.005 Q_"ref" (alpha_1) + 10^(-5), quad abs(Delta M) <= tau_M = 0.002 L abs(C_N (alpha_1)) $
  #noindent When the table does not use the normal force and the moment of that case, only $C_A$ is compared.

  #heading(level: 2, numbering: none)[A.6. Sensitivity to the thrust axis] <app-a6>
  With the apogee under the baseline conditions $h_0$, and the apogees $h_k$ with the thrust axis tilted by $delta = 0.5°$ in four directions fixed to the rail (nose up, nose down, left, right),
  $ c_delta = max_(k = 1, dots, 4) abs(h_k / h_0 - 1) $
  #noindent is shown in #ref(<fig-sens>). IgnisYeet warns when $c_delta$ exceeds 10~%. The tilt of 0.5° and the threshold of 10~% were chosen after looking at the computations of the six rockets of this paper and have not been checked on other rockets.

  #heading(level: 2, numbering: none)[A.7. Landing dispersion and comparison of the landing points] <app-a7>
  Let $bold(m)$ be the mean and $bold(S)$ the covariance (denominator $n - 1$) of the landing points $bold(p)_i$ of the Monte Carlo analysis (east and north from the launch site, with the descent that actually happened). The distance of the actual landing point $bold(p)$ is
  $ r = sqrt((bold(p) - bold(m))^top bold(S)^(-1) (bold(p) - bold(m))) $
  #noindent (Mahalanobis distance #cite(<johnson>)). If $r <= k$, $bold(p)$ lies inside the $k sigma$ ellipse. For the wind grid we checked whether $bold(p)$ lies inside the ring that connects the landing points of 36 azimuths at each wind speed. The actual landing points are: for CANVAS, the position where the GNSS of the logger stopped on the ground; for Violet, the recovery point in the report; for Hibari 1, the splash-down point of the rocket in the report; for Croffle, a mark on the sea seen from a boat. The computations are the flights with the wind of the day (for Hibari 1, the wind measured by the CanSat and the launch elevation of 75° on the day, from the report). The drag area of the CANVAS parachute was set from the design descent speed of 12.2~m/s #cite(<knacke>), and its deployment 1.4~s after apogee from the recorded time. There are 1000 samples, with the default standard deviations of the variations of the tool. The estimated landing point is $bold(m)$, and its difference from the actual landing point is $abs(bold(p) - bold(m))$ (for Violet, the mean leaves out the 1–2 of the 1000 samples that did not land within 60~s).

  #heading(level: 2, numbering: none)[A.8. Direction of the disturbance on CANVAS] <app-a8>
  From the angular velocity $bold(omega)$ of the gyro in the axes of the logger ($z$ along the body axis, forwards $-z$), the lateral disturbing moment per unit moment of inertia was obtained from Euler's equations for an axisymmetric body:
  $ bold(u) = vec(dot(omega)_x - (1 - kappa) omega_y omega_z, dot(omega)_y + (1 - kappa) omega_x omega_z) - K q vec(hat(v)_y, -hat(v)_x) $
  #noindent where $kappa = 0.011$ is the ratio of the axial to the lateral moment of inertia and $dot(bold(omega))$ is a central difference. The second term on the right is the aerodynamic restoring moment due to the angle of attack; $K = 0.0142$ Pa#super[−1]s#super[−2] was obtained from the period of the oscillation in the records of the coast ($q = rho V^2 \/ 2$, $rho = 1.15$ kg/m³). $hat(bold(v))$ is the direction of the airspeed, with the wind of the day subtracted, in the axes of the logger. The direction in #ref(<fig-cause>)\(d) is $psi = op("atan2")(overline(u)_y, overline(u)_x)$ from the means $overline(bold(u))$ over 0.1~s.
]

#[
  #show figure: set block(breakable: true)
  #set par(first-line-indent: (amount: 1em, all: true))
  #heading(numbering: none, outlined: false)[Appendix B. Baseline computations and measurements] <app-b>
  #ref(<tab-results>) gives the values of #ref(<fig-summary>) of the main text. The baseline conditions are: for Chisha, the thrust file used as it is; for Croffle, the planned wind of 3~m/s, the launch azimuth of 170° and the mass weighed on the day; for Hibari 1, the launch elevation of 80° and the azimuth of 120° of the spec sheet; for Violet, the in-flight thrust and the planned wind; for CANVAS, the in-flight thrust (offset calibration) and no wind; for Project-e, the planned wind. The kind "prediction" is a computation that uses no records of the flight, "thrust from flight" one in which only the thrust is derived from the onboard accelerometer, and "reference" a result with exit 3.
  #figure(
    table(columns: (auto, auto, auto, auto, auto, auto), align: (left, left, right, right, left, center), stroke: none,
      rule,
      table.header([Rocket], [Method], [Apogee [m]], [Deviation], [Kind], [exit]),
      mid,
      ..results_cells,
      rule),
    caption: [Apogee and deviation under the baseline conditions. The first row of each rocket is the measurement (m). †: exit 3 (reference). For Chisha there are two Euler tables, with the limiter frozen and free.], placement: top) <tab-results>
]

#set par(first-line-indent: (amount: 1em, all: true))
#heading(numbering: none)[Appendix C. Supplementary figures] <app-c>
#heading(level: 2, numbering: none)[C.1. Thrust records] <app-c1>
#ref(<fig-thrust>) shows the thrust records. (a) is the static firing and the in-flight thrust of HyperTEK; (b) and (c) are thrust-stand records. The in-flight thrust of the two HyperTEK rockets was about 10~% lower than in the static firing, and the burning ended earlier ((a)). In the thrust-stand records a force remained after burnout without pressure and decayed over several minutes ((b), (c)). How this offset changed during the burning is not recorded, so the reading of the thrust file was computed as a range (the range due to the input parameters of #ref(<fig-spread>)).

#figure(image("fig/g05_thrust.pdf", width: 100%), caption: [Thrust records. (a) Static firing and in-flight thrust of HyperTEK. (b) Raw thrust-stand record of Croffle (waffle) and the thrust file used in the computations; dashed line: the offset after burnout. (c) Thrust-stand reading of Hibari 1 (castella) (solid, left axis; off scale during the burning) and tank pressure (dashed, right axis).], placement: top) <fig-thrust>

#heading(level: 2, numbering: none)[C.2. Aerodynamic coefficients] <app-c2>
#ref(<fig-coeffs>) shows the aerodynamic coefficients at Mach 0.3 for each method (definitions in Appendix #link(<app-a2>)[A.2]). There are no measurements; this compares the methods with each other. The normal-force slope is smallest with Barrowman for every rocket, and the static margin increases in the order Barrowman, panel method, Euler, RANS. The difference in the axial-force coefficient between the methods (relative to the smallest value) is 10–34~% depending on the rocket, and largest for Chisha with its aft step.

#figure(image("fig/g07_coeffs.pdf", width: 100%), placement: top, caption: [Aerodynamic coefficients of each rocket and method (Mach 0.3). (a) Normal-force slope (secant at 4° angle of attack), (b) static margin at launch (dashed: 1~cal), (c) axial-force coefficient (zero angle of attack, power off). The static margin of Croffle uses the centre of gravity weighed on the day.]) <fig-coeffs>

#heading(level: 2, numbering: none)[C.3. Computation reproducing the pitch-over of CANVAS] <app-c3>
#ref(<fig-cause>) shows the computations that reproduce the pitch-over of CANVAS, and the records. A lateral moment fixed to the rocket and acting only during burning (about 3–4~N·m) was added to the computation and fitted to the recorded elevation of the body axis after rail exit (this form was chosen after seeing the records). These computations also come close to the sideways deviation, which was not used in the fit, and give apogees of +3 to +7~% from the measurement ((a)–(c)). The direction of the disturbance derived from the records ((d), Appendix #link(<app-a8>)[A.8]) stays nearly constant relative to the logger during burning even as the rocket rolls, and changes after burnout. The disturbance therefore sits on the thrust side of the rocket and is likely a tilted thrust axis, an offset centre of gravity or a lateral vent, which the records cannot separate.

#figure(image("fig/g09_cause.pdf", width: 100%), placement: top, caption: [Computations that reproduce the pitch-over of CANVAS, and the records. (a) Change in the elevation of the body axis (from rail exit); the constant thrust-side moment was fitted to this alone. (b) Sideways deviation from the launch plane (not used in the fit). (c) Height (grey band: barometer). (d) Direction of the disturbance derived from the records (from the axes of the logger, black dots); grey solid line: roll angle; grey dashed line: the direction if the disturbance were fixed to the launch site; shading: burning. In (a)–(c), the solid lines are the constant moment fitted with Euler and panel aerodynamics, four of each; the dashed lines the computation with a kick right after rail exit and a constant side force; the dotted lines the computation without external forces.]) <fig-cause>

// the floating figures of appendix C are placed before the references
#place.flush()
#[
  #set text(lang: "en", size: 9pt)
  #set par(leading: 0.62em, spacing: 0.62em)
  #bibliography("refs.bib", title: [References], style: "apj-linked.csl")
]
