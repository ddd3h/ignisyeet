// IY-TR-2026-02 (Japanese): the body in two columns, the appendices and the references after it in one column on the
// same page, in the layout of the IgnisYeet technical reports (iyreport.typ, with ignisyeet-logo.pdf). The figures
// fig/*.pdf and the table cells of tab_results.typ were made from the launch records of CORE, which are not published;
// they are kept here as they are. Compile with  typst compile paper.typ  (from this directory).
// With --input qa=1 the figures are laid out but not drawn (the text of that PDF is the body only).
#import "iyreport.typ": iy-page, iy-front, accent, dark
#set document(title: "COREの打上げ記録による飛行シミュレータ IgnisYeet の到達高度の検証", author: ("西濱大将", "CORE"))
#set columns(gutter: 22pt)
#set text(font: ("STIX Two Text", "IPAexMincho"), size: 10pt, lang: "ja", cjk-latin-spacing: auto)
#let gothic = ("STIX Two Text", "Noto Sans CJK JP")   // set in bold wherever it is used
// Every paragraph is indented, except the text that continues a sentence after a display equation (#noindent there).
#set par(justify: true, first-line-indent: (amount: 1em, all: true), leading: 0.85em, spacing: 0.85em)
#let noindent = h(-1em)
#show heading: set text(font: gothic, weight: "bold")
#set heading(numbering: "1.1")
#let web = sys.inputs.at("web", default: "0") == "1"
// the number of a numbered heading and a gap after it
#let headnum(it) = if it.numbering != none { counter(heading).display(it.numbering) + h(1em) }
#show heading.where(level: 1): it => if web { block(above: 20pt, below: 9pt, sticky: true, text(size: 10.5pt, it)) } else {
  block(above: 18pt, below: 8pt, sticky: true, text(size: 10.6pt, fill: accent, headnum(it) + it.body)) }
#show heading.where(level: 2): it => if web { block(above: 14pt, below: 8pt, sticky: true, text(size: 9.5pt, it)) } else {
  block(above: 11pt, below: 5pt, sticky: true, text(size: 10pt, headnum(it) + it.body)) }
#show math.equation: set text(font: ("STIX Two Math", "IPAexMincho"))
// MathML has no overline; the HTML export writes it as an accent (the same bar over the symbol)
#show math.overline: it => if sys.inputs.at("web", default: "0") == "1" { math.accent(it.body, "\u{203E}") } else { it }
#set math.equation(numbering: "(1)")
#show figure.where(kind: image): set figure(supplement: [図])
#show figure.where(kind: table): set figure(supplement: [表])
#show figure: set block(above: 10pt, below: 10pt)
#set place(clearance: 12pt)
#set figure.caption(separator: [　])
#show figure.caption: set text(size: 8.5pt)
#show figure.caption: it => if sys.inputs.at("web", default: "0") == "1" { html.elem("figcaption")[#strong[#it.supplement #context it.counter.display(it.numbering)]#it.separator#it.body] } else { align(left)[#text(font: gothic, weight: "bold", fill: accent)[#it.supplement #context it.counter.display(it.numbering)]#it.separator#it.body] }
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
    [式~#link(el.location(), text(fill: linkblue, numbering(el.numbering, ..counter(math.equation).at(el.location()))))]
  } else { set text(fill: linkblue); it }
}
// a citation in author-year form as in ApJ (apj-linked.csl): the parentheses in black, "Author Year" a blue link to the entry;
// a narrative citation is written "Roe #cite(<roe>, form: "year")", which gives "Roe (1981)" with the year as the link
#show cite: set text(lang: "en")      // "et al.", as in ApJ
#let incite = state("incite", false)
#show cite: it => context { if incite.get() or it.form not in ("normal", "year") { text(fill: linkblue, it) } else [(#text(fill: linkblue, it))] }
// several works in one pair of parentheses, separated by semicolons as in ApJ: #cites(<a>, <b>)
#let cites(..ks) = { incite.update(true); [(#ks.pos().map(k => cite(k)).join("; "))]; incite.update(false) }
// a narrative citation "Author (Year)": the author and the year are links, the parentheses black
#let citet(k) = [#cite(k, form: "author") #cite(k, form: "year")]
#show link: set text(fill: linkblue)
#let qa = sys.inputs.at("qa", default: "0") == "1"
// With --input web=1 (HTML export for the R&D page) the masthead, the title block and the two columns are left out;
// the page writes the title itself, and the abstract becomes a heading and a paragraph.
#show: it => if web { it } else { iy-page(kind: "技術報告", date: "2026年12月", report-id: "IY-TR-2026-02",
  short-title: [COREの打上げ記録による IgnisYeet の検証], notice: [© 2026 西濱 大将 (NISHIHAMA Daisuke)、CORE.], it) }
// the gap between table notes: the HTML export drops h(), so the web gets none
#let notegap = if web [] else { h(0.8em) }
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

#let abstract = [飛行シミュレータ IgnisYeet は、これまで弾道射場試験や他のシミュレータとの比較で確かめてきたが、実際の打上げと比べたことはなかった。本研究では、学生ロケット団体 CORE の過去の打上げのうち、機体の形、推力、実測の高度がそろった 6 機について、IgnisYeet が計算する到達高度を実測と比べた。空力は Barrowman 法、パネル法、Euler CFD、RANS CFD の 4 手法で計算した。その結果、市販の小型ハイブリッドモータ HyperTEK を使った 2 機を除く 4 機では、到達高度の誤差が約 4~% であった。入力パラメータの幅を求められた 5 機では、空力手法による頂点の差は、推力や風などの入力パラメータの誤差による差より小さく、1 回の計算が 1 秒未満から数十秒で終わる Barrowman 法とパネル法でも、CFD と同程度の頂点が得られる。HyperTEK の 2 機は 4 手法とも 31〜34 % 高く出た。そのうち記録の多い CANVAS では、レール離脱の直後に機体が大きく首を振り、斜めに飛んでいた。機体のジャイロと加速度計の記録から、首振りを含む実際の飛行経路を求めると、頂点は実測と合った。また、着地点の記録がある 3 機では、落下分散から推定した着地点が実際の着地点から 0.5 km 以内にあり、着地点も精度よく推定できた。さらに、CORE がこれまで使ってきた飛行シミュレータ FROGS と比べると、精度は同等であった。そのうえ IgnisYeet は、空力係数を機体の形から短時間で計算し、外乱に敏感な機体には警告を出すなど、機体の設計に役立つ機能をもつ。]
#if web [
  #heading(numbering: none, outlined: false)[要旨] <sec-abstract>
  #abstract
] else [
#iy-front(
  title: [COREの打上げ記録による飛行シミュレータ\ IgnisYeet の到達高度の検証],
  subtitle: [Validation of the Flight Simulator IgnisYeet against Launch Records of CORE],
  title-font: gothic,
  authors: [西濱 大将#text(fill: accent, super[\*])、CORE],
  contact: ([#text(fill: accent)[\*]~連絡先：#link("mailto:daisukenishihama63@gmail.com")[daisukenishihama63\@gmail.com]], link("https://github.com/ddd3h/ignisyeet")),
  abstract-label: [要旨],
  abstract: abstract,
  keywords-label: [キーワード],
  keywords: ("飛行シミュレーション", "空力推算", "数値流体力学", "学生ロケット", "検証"),
  label-font: gothic,
  label-tracking: (0pt, 0pt),
)
]

#twocol[
= はじめに
ロケットの打上げでは、到達高度と安定性を飛行シミュレータで予測し、回収の計画や打上げの安全審査に使う。広く使われている既存シミュレータには OpenRocket #cite(<niskanen>) や RocketPy #cite(<ceotto2021rocketpy>) がある。IgnisYeet は、機体の形から空力を求めて 6 自由度の飛翔 #cite(<etkin>) を計算するシミュレータで、空力の計算に、速い理論式から CFD までの 4 つの手法を持つ。

IgnisYeet の空力は、これまで Basic Finner の弾道射場試験 #cite(<dupuis1997basicfinner>) や既存のシミュレータとの比較で確かめてきた。しかし、シミュレータが実際の現象をどれだけ再現するかは、実測との比較で確かめる必要がある #cite(<oberkampf2010>)。IgnisYeet は、実際の打上げと比べたことはない。そのため、学生ロケットの設計に使ったときに到達高度がどれだけ外れるのか、計算に時間のかかる CFD まで使う必要があるのかは分かっていなかった。

そこで本研究では、学生ロケット団体 Challengers of Rocket Engineering（CORE）の過去の打上げ記録を使い、IgnisYeet が計算する到達高度を実測と比べる。そして、到達高度の誤差の大きさを調べ、空力の手法どうしで結果を比べる。

= 方法
#ref(<fig-flow>)に比較の方法を示す。CORE の記録から機体の形、推力、打上げ条件を作って IgnisYeet（version 0.5.0）で到達高度を計算し、同じ打上げの飛行ログの気圧から求めた実測の到達高度と比べる。

#figure(image("fig/g01_flow.pdf", width: 100%), caption: [比較の方法。CORE の記録から入力パラメータを作って IgnisYeet で頂点高度を計算し、飛行ログの気圧から求めた実測の到達高度と比べる。], placement: top, scope: "parent") <fig-flow>

== 対象の機体
2016〜2024 年の CORE の打上げのうち、機体の形、推力の記録、実測の高度がそろった 6 機を用いた。#ref(<tab-rockets>)に各機の打上げ、モータ、推力の記録、実測の到達高度を、#ref(<fig-shapes>)に各機の形を示す。全長は 1.4〜2.5~m、実測の到達高度は約 190〜1290~m である。推力は、3 機が地上燃焼試験の記録、残る 3 機が機上の加速度計から作った飛行中の推力である（付録 #link(<app-a4>)[A.4]）。実測値の誤差は機体によって異なる（#secref(<sec-limits>) 節）。

// the narrow column of the two-column layout: this table in smaller type, so that no cell wraps
#[
#show table: set text(size: 7.6pt)
#figure(
  table(columns: (auto, auto, auto, auto, auto), align: (left, left, left, left, left), stroke: none, inset: (x: 1.8pt, y: 2.6pt),
    rule,
    table.header([機体], [打上げ], [モータ], [推力の記録], [実測 [m]]),
    mid,
    [萵苣], [2023-08], [LIATRIS.parsley], [地上燃焼試験], [1178#super[a]],
    [くろっふる], [2024-03], [Luciferia.waffle], [地上燃焼試験], [589.8〜595.1],
    [ひばり1], [2021-03], [LIATRIS.castella], [地上燃焼試験], [549.0〜558.7#super[b]],
    [Violet], [2022-11], [HyperTEK J250], [飛行中], [207.7〜209.0],
    [CANVAS], [2022-03], [HyperTEK J250], [飛行中], [189.5〜191.7],
    [Project-e], [2022-08], [LIATRIS.musica], [飛行中], [1274〜1292],
    rule,
    table.cell(colspan: 5, inset: (x: 3pt, top: 3pt))[#set text(size: 7.2pt); #super[a] 団体の報告値。#notegap#super[b] 暫定値は 554.8~m。]),
  caption: [対象の 6 機。推力の記録は、地上燃焼試験の記録か、飛行中の機上の加速度計から作ったもの。実測は、飛行ログの気圧を当日の気温で計算し直した到達高度。],
  placement: top,
) <tab-rockets>
]

#figure(image("fig/g02_shapes.pdf", width: 100%), caption: [対象の 6 機の形（同じ縮尺）。諸元表と図面から作った形状を IgnisYeet が抽出したもの。全長と直径を添えた。], placement: top) <fig-shapes>

== 計算
空力は 4 つの手法で計算した。#ref(<tab-methods>)に、各手法が何を解くかと計算時間を示す。Barrowman 法とパネル法は 1 台の PC で速く計算でき、空力表から飛翔までの 1 回の計算は、くろっふるで 0.1 秒と 8 秒であった。Euler と RANS の流れの計算には SU2 8.3.0 #cite(<su2>) を、メッシュの作成には Gmsh 4.15.2 #cite(<gmsh>) を用いた。対流項には #citet(<roe>) の近似リーマン解法、2 次精度の外挿には #citet(<venkat>) の制限関数、RANS の乱流モデルには Spalart–Allmaras モデル #cite(<spalart1992>) を使う。CFD は計算クラスタで、1 機の係数表に 0.5〜8 時間かかった。

計算の条件は、打上げ前に既知であった条件（質量、射角、主催者の計画の風）を基本とし、これを標準の条件と呼ぶ。機体ごとの標準の条件は付録 #link(<app-b>)[B] に示す。

#figure(
  table(columns: (auto, 1fr, 28%), align: (left, left, left), stroke: none,
    rule,
    table.header([手法], [解法], [計算時間]),
    mid,
    [Barrowman], [機首・胴・フィンごとの理論式 #cite(<barrowman>) を足す。抗力は経験式 #cite(<hoerner>)], [1 秒未満],
    [パネル法], [機体の表面を小さな板に分け、粘性のない流れを解く #cites(<hesssmith>, <katz>)。摩擦などは経験式], [数秒〜数十秒],
    [Euler CFD], [空間をメッシュで区切り、粘性のない圧縮性の流れを解く。摩擦と底面は経験式], [約 0.5〜4 時間（36〜128 コア）],
    [RANS CFD], [粘性と乱流（乱流モデル）を入れ、壁の近くの境界層まで解く。底面は経験式], [約 1〜8 時間（64 コア）],
    rule),
  caption: [空力の 4 手法。6 機すべてを 4 手法で計算した。計算時間は、Barrowman とパネル法が空力表から飛翔までの 1 回の計算（1 台の PC）、CFD が 1 機の係数表を作る時間（計算クラスタ）である。],
  placement: top,
) <tab-methods>

== 実測の到達高度
実測の到達高度は、飛行ログの気圧から当日の気温で計算し直した（付録 #link(<app-a3>)[A.3]）。データロガーの多くは基板の温度や標準大気 #cite(<us76>) で高度を出すため、記録上の高度は実際とずれる。たとえば Project-e の記録上の高度は、計算し直した値より 5〜7~% 高かった。

== 評価の方法
計算と実測の差は
$ "実測比" = h_"計算" / h_"実測" - 1 $ <eq-ratio>
#noindent で表す。実測に幅があるときは幅の両端で計算し、「〜」で示す（付録 #link(<app-a1>)[A.1]）。

IgnisYeet は、静的に不安定と判定した飛翔と、収束しなかった CFD の結果を使った飛翔を、予測として使えないものとして示す（終了コード exit 3、付録 #link(<app-a2>)[A.2]、#link(<app-a5>)[A.5]）。本稿ではこれらを参考とし、精度の評価には加えない。また、誤差の原因は、結果に合わせて説明を作らないように、仮説と判定の基準を先に決めてから調べた（事前登録 #cite(<nosek2018>)）。

= 結果 <sec-results>
== HyperTEK の 2 機を除く 4 機の誤差は約 4~%
#ref(<fig-summary>)に、各機の標準の条件での実測比を示す（値は付録 #link(<app-b>)[B]）。市販の小型ハイブリッドモータ HyperTEK（J250）を使った Violet と CANVAS は別の原因で大きくずれたので（#secref(<sec-hypertek>) 節）、まず残る 4 機を見る。この 4 機の参考を除く 15 個の結果では、誤差の絶対値が 3.7~±~2.6~%（中央値 ± 標準偏差、付録 #link(<app-a1>)[A.1]）で、最も大きいものでも 8~% であった。#ref(<fig-error>)に、この 15 個の結果の誤差を、符号付き (a) と絶対値 (b) で示す。符号付きの誤差に正規分布でフィッティングを行うと、平均は −0.9~%、標準偏差は 4.6~% で、中央値は +0.1~% である。くろっふるは高く、ひばり1 は低く出ており、機体ごとのずれが打ち消し合うので、全体として一方への偏りはない。

ただし、萵苣の Barrowman 法は、後部の細いハウジングで圧力中心を前に見積もり、機体を静的に不安定と判定した。そのため頂点は実測の 3 分の 1 にとどまった（−68~%）。IgnisYeet はこの結果に exit 3 を返すので、利用者はこれを予測として扱わずに済む。同じ機体を、パネル法と Euler CFD は安定と判定し、頂点は実測の −5〜+1~% であった。

#figure(image("fig/g03_summary.pdf", width: 100%), caption: [各機の標準の条件での実測比。記号は手法（● Barrowman、■ パネル法、▲ Euler、◆ RANS）で、白抜きは exit 3（参考）。灰色の帯は実測の幅、点線は ±10~%。CANVAS の × ＋ ＊ は記録から求めた頂点で、①と②はジャイロと加速度計の記録を加速度計の 2 通りの校正で積分したもの、③は IgnisYeet の計算で、燃焼終了の時点で機体が飛ぶ向きの仰角だけを記録に合わせたものである。], placement: top, scope: "parent") <fig-summary>

#figure(image("fig/g15_error.pdf", width: 100%), placement: top, caption: [HyperTEK の 2 機を除く 4 機の 15 の結果の誤差（実測の幅の中央に対して、付録 #link(<app-a1>)[A.1]）。(a) 符号付き。棒は機体ごとの結果の数を積み上げたもの、曲線は当てはめた正規分布（平均 −0.9~%、標準偏差 4.6~%、標準偏差は不偏推定）、破線は中央値。(b) 絶対値。曲線は (a) の正規分布から求めた絶対値の分布、破線と灰色の帯は中央値と ± 標準偏差。]) <fig-error>

== 空力手法の差は入力パラメータの誤差より小さい <sec-inputs>
#ref(<fig-spread>)に、空力手法による頂点の幅と、推力の読み方、風、質量などの入力パラメータによる頂点の幅を並べて示す（付録 #link(<app-a1>)[A.1]）。手法による幅は 1〜6~% である。萵苣は推力台の記録がないので、入力パラメータの幅を十分には求められない。残る 5 機では、入力パラメータによる幅（8〜29~%）のほうが大きい。たとえば推力台の記録には燃焼の後にもずれが残り（付録 #link(<app-c1>)[C.1]）、その読み方だけで、ひばり1 の実測比は −16〜+15~% の間で変わる。Project-e では、ありうる風の範囲で頂点が 910〜1370~m の間で変わり、4 手法の差（2~%）よりはるかに大きい。

つまり、入力パラメータの幅を求められた 5 機では、空力手法を CFD に替えても、頂点の違いは入力パラメータの誤差の幅に収まる。軸力係数は手法によって 10〜34~% 違うが（付録 #link(<app-c2>)[C.2]）、頂点の違いは数 % にとどまる。

#figure(image("fig/g06_spread.pdf", width: 100%), placement: top, caption: [空力手法による頂点の幅（塗りつぶし）と、入力パラメータによる頂点の幅（斜線、パネル法）。どちらも実測の中央に対する割合（付録 #link(<app-a1>)[A.1]）。萵苣の入力パラメータの幅は図面と CAD の差だけで、推力の読みは数えていない（根拠となる推力台の記録がない）。]) <fig-spread>

== HyperTEK の 2 機のずれは首振りによるとみられる <sec-hypertek>
HyperTEK の 2 機は、4 手法とも同じように 31〜34~% 高く出た。手法の違いが原因なら、ずれは手法ごとに変わるはずである。そこで、飛行中の機体の動きを、記録の最も多い CANVAS で調べた。#ref(<fig-canvas>)に、CANVAS の高さと、機軸の仰角と飛ぶ向きの仰角を、記録と IgnisYeet の計算で比べて示す。CANVAS では、レール離脱の直後に機軸が下を向き、仰角が 80° から 43° まで下がった（#ref(<fig-canvas>)\(b)）。推力は機軸に沿って働くので、飛ぶ向きも水平の側へ傾いた。燃焼終了の時点の飛ぶ向きの仰角は 52° で、計算の 77〜80° よりずっと低い。斜めに飛ぶと上向きの速さが減るので、頂点は低くなる。この首振りは、ノーズカメラに写った太陽の動きと、地上カメラの映像でも確かめた。

ジャイロと加速度計の記録を積分して、首振りを含む実際の飛行経路を求めると、頂点は加速度計の 2 通りの校正で実測の −6〜+4~% となり、実測をはさむ（#ref(<fig-summary>)の ① ②）。したがって CANVAS のずれの主な原因は、この首振りである。また、燃焼中だけ働く横向きのモーメントを計算に加えると、頂点は実測の +3〜+7~% となった（付録 #link(<app-c3>)[C.3]）。

Violet にはジャイロがなく、首振りは直接確かめられない。ただし、惰性中の横向きの加速度は計算の 20 倍以上あり、機体が大きく揺れていた。CANVAS と同じ大きさのモーメントを入れると、差はおよそ半分（+15〜+18~%）になる。Violet の記録は、首振りが主因であることと矛盾しない。以上から、HyperTEK の 2 機のずれの主因は、飛行中の外乱により機体が首を振り、斜めに飛んだことと考えられる。

#figure(image("fig/g08_canvas.pdf", width: 100%), placement: top, caption: [CANVAS の記録と IgnisYeet の計算。(a) 高さ。細い実線と灰色の帯は気圧計から求めた高さ（帯は当日の気温の 2 通りの見積もりによる幅）。(b) 機軸の仰角（実線）と飛ぶ向きの仰角（破線）。黒は記録（ジャイロと加速度計の積分）、青は IgnisYeet の計算（Barrowman、首振りなし、当日の風）。]) <fig-canvas>

= 考察
== 設計に使うときの精度と速さ
4 機での誤差は約 4~% で、入力パラメータの誤差による頂点の幅（8〜29~%）と同じ程度か、それより小さい。手法による差はさらに小さいので、IgnisYeet の予測の精度を主に左右しているのは、空力の計算ではなく、推力、風、質量といった入力パラメータと考えられる。そのため設計の計算には、1 回が 1 秒未満から数十秒で終わる Barrowman 法かパネル法で足りる。また、CFD を使う前に、推力台の零点、当日の質量、風を確かめる価値がある。

ただし、萵苣のように後部に急な段差がある機体では、Barrowman 法だけが、他の 3 手法と違って静的に不安定と判定する。このような機体ではパネル法を使い、形が特殊なときは CFD で確かめればよい。

== レール離脱の遅い機体は外乱に敏感である <sec-sensitive>
6 機はどれもレール離脱速度が 18〜22~m/s と遅い。#ref(<fig-sens>)に、推力軸を 0.5° 傾けたときの頂点の変化を示す。6 機では頂点が最大で 7〜86~% 変わり、離脱速度が 46~m/s のサンプル機体の 5~% よりはるかに大きい。こうした機体でも、実際の外乱が小さければ予測は合う。合った 4 機はその例で、HyperTEK の 2 機では、この敏感さに大きな外乱が重なったとみられる。

そのため、離脱の遅い機体の予測には、入力パラメータとは別に、外乱による幅を持たせる必要がある。IgnisYeet はこの感度を飛翔ごとに計算し、頂点の変化が 10~% を超えると警告する（付録 #link(<app-a6>)[A.6]）。

#figure(image("fig/g12_sens.pdf", width: 100%), placement: top, caption: [推力軸を 0.5° 傾けたときの頂点高度の変化（4 つの向きの最大、付録 #link(<app-a6>)[A.6]）とレール離脱速度。白抜きは IgnisYeet のサンプル機体、破線は警告の境目 10~%。計算同士の比較で、実測ではない。]) <fig-sens>

== 着地点は 0.5~km 以内で推定できる
IgnisYeet は、到達高度だけでなく着地点も精度よく推定できる。#ref(<fig-landing>)に、IgnisYeet が推定した着地点と実際の着地点を、射点からの東と北で示す。着地点の記録がある CANVAS、Violet、ひばり1 では、落下分散から推定した着地点（モンテカルロ解析 #cite(<metropolis>) の着地点の平均）が、実際の着地点から 0.5~km 以内にあった（付録 A.7）。パラシュートで降りた CANVAS と Violet では 140〜210~m、弾道落下したひばり1 では 450〜490~m である。計算は当日の風の飛翔で、降下の形も実際に合わせた。

空力手法による推定の違いは 20〜40~m で、推定の誤差よりずっと小さい。そのため着地点の推定でも、到達高度と同じく、速い Barrowman 法やパネル法で足りる。残る誤差の原因としては、首振りのような飛行中の動きと、風が考えられる。たとえば CANVAS の着地点は推定より東にずれたが、これは記録で機体が傾いて飛んだ向きと一致する（#secref(<sec-hypertek>) 節）。

なお、くろっふるの記録はボートから見た海上の目印だけで、何を示すかは分からない。計算の射方位も、資料の値と GNSS の軌跡が食い違うので、比べていない（#ref(<fig-landing>) に参考として示す）。

#figure(image("fig/g13_landing.pdf", width: 100%), placement: top, scope: "parent", caption: [推定した着地点と実際の着地点（射点からの東と北）。記号は手法ごとの推定した着地点（モンテカルロ解析 1000 サンプルの平均）、楕円はその 3σ 楕円、細い灰色の輪は風速 1〜7~m/s ごとの着地点（パネル法）、点線の円は実際の着地点から 0.5~km。CANVAS と Violet はパラシュート降下、ひばり1 とくろっふるは弾道落下。くろっふるの着地点はボートから見た海上の目印で、参考。]) <fig-landing>



== FROGS と比べて精度は同等である <sec-frogs>
CORE はこれまで、自作の飛行シミュレータ FROGS で到達高度と落下分散を予測し、打上げの審査に用いてきた。IgnisYeet が同じ役割を担えるかを、CORE の審査書と報告書にある FROGS の値と比べて確かめた。#ref(<fig-frogs>)に、二つのツールの比較として、(a) 2 機の到達高度の実測比と、(b) Violet の弾道落下の着地点の輪を示す。

まず Violet について、FROGS と同じ推力の記録、質量、射角、風で IgnisYeet を計算し、FROGS の結果と比べた。弾道落下の着地点の輪は、風速 1〜8~m/s のどれでも FROGS の輪とほぼ重なった（#ref(<fig-frogs>)\(b)）。輪の中心の差は 31〜37~m、大きさの差は 1 割程度である。到達高度は IgnisYeet が FROGS より 4〜9~% 高かった。

次に、FROGS の飛行前の予測と同じ射角、風、推力の出どころで IgnisYeet を計算し、二つのツールの到達高度を実測と比べた。萵苣では IgnisYeet が FROGS より実測に近く、くろっふるでは同程度だった（#ref(<fig-frogs>)\(a)）。また FROGS の値は、どちらの機体でも、IgnisYeet で推力の読み方や風などの入力パラメータを変えたときの幅の中か、その端にある。二つのツールの差は入力パラメータの誤差の中に収まっていた。Violet は、#secref(<sec-hypertek>) 節の飛行中の外乱で実測が下がったとみられるので、実測との比較から除いた。

したがって、比べた範囲では IgnisYeet は FROGS と同等の精度をもち、FROGS に代えて使っても、予測の精度は落ちないと考えられる。そのうえ IgnisYeet は、空力係数を機体の形から計算し、外乱に敏感な機体には警告を出すなど、機体の設計に役立つ機能をもつ（付録 #link(<app-a6>)[A.6]）。

#figure(image("fig/g14_frogs.pdf", width: 100%), placement: top, scope: "parent", caption: [IgnisYeet と CORE の FROGS の比較。(a) 到達高度の実測比（実測の幅の中央に対して）。Violet は飛行中の外乱で実測が下がったとみられるため除いた。灰色の帯は IgnisYeet（パネル法）で推力の読み方、風、質量などの入力パラメータを変えたときの幅（付録 #link(<app-a1>)[A.1] の入力パラメータによる幅。萵苣は推力の末尾の読み方を含む）、線と■は FROGS と同じ射角、風、推力の出どころで計算した IgnisYeet（exit 0 の手法の幅とパネル法）、◇は FROGS の飛行前の予測。(b) Violet の弾道落下の着地点の輪（射角 78°、風速 1〜8~m/s、射点からの東と北）。実線は FROGS（CORE の図から読み取ったもの）、破線は同じ推力、質量、射角、風の IgnisYeet（パネル法）。]) <fig-frogs>

== 限界 <sec-limits>
以上の結果は、6 機の 1 回ずつの飛行にもとづく目安であり、風や射角などの入力パラメータにも誤差がある。そのため、4 機で誤差が約 4~% だったことは、どの機体でもこの精度が出ることを保証しない。また、萵苣の実測値は団体の報告値で測ったセンサーが分からず、ひばり1 の実測値は 2 つの気圧計を突き合わせて決めた暫定値である。CANVAS が首を振ったことは記録で確かめたが、なぜ首を振ったかは分かっていない。燃焼中に機体を横へ押す力が働いたと考えると記録をよく説明できる。Violet の首振りは確かめられていない。着地点は、Violet が報告書の回収地点で、ひばり1 は落ちた機体の下部の着水点を機体全体の弾道落下と比べた。また、ツールの既定のばらつきで求めた落下分散の広がり（3σ 楕円）は、推定の誤差より狭く、実際の着地点を含まなかった。保安域を考えるときは、推定した着地点のまわりに 0.5~km 程度の誤差を見込む必要がある。

// the last page of the body: the conclusions start the right-hand column, so that both columns are used
#colbreak()
= 結論
CORE の打上げ記録 6 機で、IgnisYeet が計算する到達高度を実測と比べた。結論は次のとおりである。
+ HyperTEK の 2 機を除く 4 機で、到達高度の誤差は約 4~%（絶対値の中央値 3.7~%、標準偏差 2.6~%）であった。
+ 着地点の記録がある 3 機で、推定した着地点は実際の着地点から 0.5~km 以内であった。
+ 入力パラメータの幅を求められた 5 機では、空力手法による差（1〜5~%）は入力パラメータの誤差（8〜29~%）より小さい。1 回の計算が 1 秒未満から数十秒で終わる Barrowman 法とパネル法でも、CFD と同程度の頂点が得られ、設計に使える。
+ HyperTEK の 2 機は 31〜34~% 高く出た。CANVAS では、レール離脱の直後に機体が首を振って斜めに飛んでおり、記録から求めた実際の飛行経路の頂点は実測と合った。ずれの主因はこの首振りであった。同じモータの Violet の記録も、これと矛盾しない。
+ CORE の FROGS と推力、質量、射角、風を同じにして計算すると、落下分散の輪は中心の差 31〜37~m で重なった。萵苣とくろっふるでは、実測との一致の差は入力パラメータの誤差の中に収まり、IgnisYeet は FROGS と同等の結果を出す。

]

#[
  #set math.equation(numbering: n => "(A" + str(n) + ")")
  #counter(math.equation).update(0)
  #heading(numbering: none)[付録 A　式と定義] <app-a>
  本文で言葉だけで述べた量を式で定義する。どれも、本文の数を出した解析とツールの判定が使う定義のとおりである。

  #heading(level: 2, numbering: none)[A.1　実測比と幅] <app-a1>
  実測比（式 #link(<eq-ratio>)[(1)]）は実測の幅 $[h_"lo", h_"hi"]$ の両端で計算し、$h_"計算" \/ h_"hi" - 1$ から $h_"計算" \/ h_"lo" - 1$ までを「〜」で示す。#ref(<fig-summary>)と#ref(<fig-spread>)は、幅の中央 $h_"mid" = (h_"lo" + h_"hi") \/ 2$ に対する値である。#ref(<fig-spread>)の二つの幅は
  $ W_"手法" = (max_(i in cal(M)) h_i - min_(i in cal(M)) h_i) / h_"mid", quad W_"入力パラメータ" = (max_(i in cal(C)) h_i - min_(i in cal(C)) h_i) / h_"mid" $
  #noindent である。$cal(M)$ は標準の条件で exit 0 の手法の頂点（萵苣はパネル法と、Euler の 2 つの表）、$cal(C)$ はパネル法で計算した行のうち、exit 0 で、種類が予測、推力は飛行から、推力の読みのものの頂点である。誤差は $abs(e_i)$（$e_i = h_i \/ h_"mid" - 1$）の中央値 ± 標準偏差で示す。HyperTEK の 2 機を除く 4 機の、標準の条件で exit 0 の 15 結果から求めた目安で、信頼区間ではない。

  #heading(level: 2, numbering: none)[A.2　空力係数] <app-a2>
  機体の直径（基準長さ）を $d$、基準面積を $S = pi d^2 \/ 4$、動圧を $q = rho V^2 \/ 2$ とし、軸力 $A$（後ろ向きを正）、法線力 $N$（迎角が正のとき正）、ノーズ先端まわりの縦揺れのモーメント $M_"n"$（機首上げを正）から
  $ C_A = A / (q S), quad C_N = N / (q S), quad C_m = M_"n" / (q S d) $
  #noindent とし、圧力中心はノーズ先端から後ろへ測って $x_"cp" = - C_m d \/ C_N$ とする（$C_N != 0$ のとき）。#ref(<fig-coeffs>)の法線力傾斜は迎角 4° の割線、静安定余裕は迎角 4° の圧力中心と発射時の重心 $x_"cg"$ から求めた。
  $ C_(N alpha) = (C_N (4°)) / (4 pi \/ 180), quad "静安定余裕" = (x_"cp" (4°) - x_"cg") / d $
  #noindent 飛行中に静安定余裕が負になると、IgnisYeet は静的に不安定と判定する（exit 3）。CFD の表の $C_A$ は、CFD の壁の軸力に、CFD では計算しない項（Euler では摩擦と底面の抗力など、RANS では底面の抗力など）を経験式で足したものである。正負の迎角を両方解いた表は、$alpha > 0$ で
  $ C_N^"表" (alpha) = (C_N (alpha) - C_N (-alpha)) / 2, quad C_A^"表" (alpha) = (C_A (alpha) + C_A (-alpha)) / 2 $
  #noindent を使い（$C_m$ は $C_N$ と同じ）、迎角 0 では $C_A$ だけを使う。#link(<app-a5>)[A.5] の $M$ は、モーメントを $q S$ で割った $M = - M_"n" \/ (q S) = - C_m d = C_N x_"cp"$（単位 m）である。

  #heading(level: 2, numbering: none)[A.3　実測の到達高度] <app-a3>
  射点の気圧 $p_0$ と頂点の気圧 $p_1$ から、気温が高さとともに一定の割合 $Gamma$ で下がる大気の静力学の式 #cite(<wallacehobbs>) で到達高度 $Delta h$ を求めた。Project-e、Violet、CANVAS は、層の平均の仮温度 $overline(T)_"v"$（高さについての平均で近似）で
  $ Delta h = R_"d" / g_0 overline(T)_"v" ln (p_0 / p_1) $
  $ overline(T)_"v" = overline(T) (1 + 0.61 dot (0.622 e) / overline(p)), quad overline(T) = T_0 - (Gamma Delta h) / 2, quad e = phi dot 6.1078 times 10^((7.5 t) \/ (t + 237.3)) "hPa" $
  #noindent とし、反復で解いた。$T_0$ と $overline(T)$ は K で表した気温（$T_0$ は地上）、$t$ は °C で表した $overline(T)$、$phi$ は相対湿度（0〜1）で、飽和水蒸気圧は #citet(<tetens>) の式による。$overline(p) = (p_0 + p_1) \/ 2$ と $e$ は hPa、$R_"d" = 287.05$ J/(kg K)、$g_0 = 9.80665$ m/s² である。これらの機体の実測の幅は、当日の気温の 2 通りの見積もり（ERA5 の再解析 #cite(<era5>) と予報）による。くろっふるは、記録の高度（標準大気の式）に放物線を当てた頂点を上限、それを当日の気温で直した値（湿度なし、$e = 0$）を下限とした。ひばり1 は
  $ Delta h = T_0 / Gamma [1 - (p_1 / p_0)^(R_"d" Gamma \/ g_0)] $
  #noindent で求め、地上の気温 283.15〜288.15~K の幅とした。萵苣は団体の報告値である。

  #heading(level: 2, numbering: none)[A.4　飛行中の推力] <app-a4>
  加速度計の機軸方向の読み（比力）$a$ から、推力 $F$ を
  $ F(t) = m(t) a(t) + D(t), quad m(t) = m_0 - m_"p" I(t) / I_"tot" $
  #noindent で求めた。$a$ と $F$ は機軸の前向きを正、$D$ は抗力の機軸方向の大きさである。加速度計は重力を感じないので、式に重力の項はない。$I(t) = integral_0^t F dif t'$ は力積、$I_"tot"$ はその総和、$m_0$ は発射時の質量で、推進剤は力積に比例して減るとした。推進剤の質量 $m_"p"$ は、CANVAS と Project-e では比推力 $I_"sp"$ から $m_"p" = I_"tot" \/ (I_"sp" g_0)$ とし、Violet ではモータの値を使った。$F$ と $m$ は反復で解いた。$D$ は、Violet と CANVAS では手法ごとの軸力係数から $D = q S C_A$、Project-e では仮定した抗力面積から求めた。CANVAS の読み $r$ は、静止中（発射台の上）の平均から 2 通りに校正した。
  $ a = r - (overline(r)_0 - g cos epsilon) quad "（ずれ）", quad a = (r g) / abs(overline(bold(r))_0) quad "（倍率）" $
  #noindent $overline(r)_0$ は機軸方向の読みの平均、$abs(overline(bold(r))_0)$ は 3 軸の読みの平均の大きさ、$epsilon$ はレールの鉛直からの傾き、$g = 9.797$ m/s² は射点の重力加速度である。

  #heading(level: 2, numbering: none)[A.5　CFD の収束の判定] <app-a5>
  式 $k$（密度、運動量、エネルギー、乱流）の残差の常用対数を反復 $n$ の関数 $ell_k (n)$ とし、一様流から解き始めた計算での最大値を $P_k$ とする（解き直したケースは、もとの計算の最大値）。最後の反復を $n_"e"$ として
  $ Delta ell_k = P_k - max_(n_"e" - 19 <= n <= n_"e") ell_k (n) $
  #noindent が、密度で 3 以上、ほかの式で 2 以上なら、残差は十分に下がったとする。係数 $Q$ は、最後の $N_"w"$ 反復（Euler 60、RANS 200）の窓で
  $ s_1 = (max Q - min Q) / 2, quad s_2 = abs(overline(Q)_"後" - overline(Q)_"前"), quad s_3 = abs(b) n_"h" $
  #noindent を求める。$overline(Q)_"前"$ と $overline(Q)_"後"$ は窓の前半と後半の平均、$b$ は最小二乗の傾き（1 反復あたり）で、$s_2$ と $s_3$ は $abs(b)$ がその標準誤差の 2 倍を超えるときだけ数える。残りの変化を見込む反復数 $n_"h"$ は、まだ下がっている残差のうち最も遅いものの時定数 $1 \/ (r ln 10)$（$r$ は 1 反復あたりに下がる桁数）で、どれも下がらなくなったあとは $2 N_"w"$ までとする。$s_1$、$s_2$、$s_3$ がすべて許容 $tau_Q = eta Q_"ref"$ 以下なら、その係数は一定とする。力の係数は $eta = 0.005$、$Q_"ref" = max(abs(overline(C)_A), abs(overline(C)_N))$（窓の平均）、圧力中心は $eta = 0.002$ で $Q_"ref" = L$（機体長）である。法線力が小さく圧力中心が決まらないときは、モーメントの係数を $eta = 0.005$、力の $Q_"ref"$ に $L \/ d$ を掛けた値で判定する。残差が十分に下がり、すべての係数が一定なら収束とする。

  RANS で一様流から解き始めた迎角 0 のケースが停滞したときは、同じ Mach 数で収束した隣のケースの解から解き直す。解き直しは、収束し、かつ停滞した結果との差 $Delta$ が次の内にあれば採る。$tau_F$ は停滞した結果の $C_A$ と $C_N$ で計算する。
  $ abs(Delta C_A), abs(Delta C_N) <= tau_F = 0.005 max(abs(C_A), abs(C_N)) + 10^(-5), quad abs(Delta x_"cp") <= 0.002 L $
  #noindent 法線力が小さいときは、圧力中心の代わりに $abs(Delta M) <= tau_F L$ とする。正負の迎角を両方解く表の迎角 0 のケースは、同じ Mach 数で正の最小の迎角 $alpha_1$ のケースの値（$Q_"ref" (alpha_1)$ はその $max(abs(C_A), abs(C_N))$）で法線力とモーメントの許容を決め、
  $ abs(Delta C_N) <= 0.005 Q_"ref" (alpha_1) + 10^(-5), quad abs(Delta M) <= tau_M = 0.002 L abs(C_N (alpha_1)) $
  #noindent とする。表がそのケースの法線力とモーメントを使わないときは、$C_A$ だけを比べる。

  #heading(level: 2, numbering: none)[A.6　推力軸の感度] <app-a6>
  標準の条件の頂点を $h_0$、推力軸をレールに固定した 4 つの向き（機首上げ、機首下げ、左右）へ $delta = 0.5°$ 傾けた頂点を $h_k$ とし、
  $ c_delta = max_(k = 1, dots, 4) abs(h_k / h_0 - 1) $
  #noindent を#ref(<fig-sens>)に示す。$c_delta$ が 10~% を超えると、IgnisYeet は警告する。傾き 0.5° と境目 10~% は本稿の 6 機の計算を見て決めたもので、ほかの機体では確かめていない。

  #heading(level: 2, numbering: none)[A.7　落下分散と着地点の比較] <app-a7>
  モンテカルロ解析の着地点 $bold(p)_i$（射点からの東と北、降下は実際に起きた形）の平均を $bold(m)$、共分散を $bold(S)$（分母 $n - 1$）とし、実際の着地点 $bold(p)$ の距離を
  $ r = sqrt((bold(p) - bold(m))^top bold(S)^(-1) (bold(p) - bold(m))) $
  #noindent とする（マハラノビス距離 #cite(<johnson>)）。$r <= k$ なら $bold(p)$ は $k sigma$ 楕円の内側にある。風の格子では、風速ごとに 36 方位の着地点を結んだ輪の内側にあるかを見た。実際の着地点は、CANVAS が記録器の GNSS が地上で止まった位置、Violet が報告書の回収地点、ひばり1 が報告書の機体の着水地点、くろっふるがボートから見た海上の目印である。計算は当日の風の飛翔（ひばり1 は CanSat で測った風と、報告書の当日の射角 75°）で、CANVAS のパラシュートは設計の降下速度 12.2~m/s から抗力面積を決め #cite(<knacke>)、開傘は記録の時刻から頂点の 1.4~s 後とした。サンプルは 1000 で、ばらつきの標準偏差はツールの既定値である。推定した着地点は $bold(m)$ で、実際の着地点との差は $abs(bold(p) - bold(m))$ である（Violet は 1000 サンプルのうち 1〜2 サンプルが 60~s 以内に着地しなかったので、それを除いた平均）。

  #heading(level: 2, numbering: none)[A.8　CANVAS の外乱の向き] <app-a8>
  記録器の軸（$z$ が機軸、前向きが $-z$）のジャイロの角速度 $bold(omega)$ から、軸対称な機体のオイラーの式で、横向きの外乱のモーメントを慣性モーメントあたりで求めた。
  $ bold(u) = vec(dot(omega)_x - (1 - kappa) omega_y omega_z, dot(omega)_y + (1 - kappa) omega_x omega_z) - K q vec(hat(v)_y, -hat(v)_x) $
  #noindent $kappa = 0.011$ は機軸まわりと横の慣性モーメントの比、$dot(bold(omega))$ は中心差分である。右辺の第 2 項は迎角による空力の復元モーメントで、$K = 0.0142$ Pa#super[−1]s#super[−2] は惰性中の記録の揺れの周期から求めた（$q = rho V^2 \/ 2$、$rho = 1.15$ kg/m³）。$hat(bold(v))$ は当日の風を引いた対気速度の向きを記録器の軸で表したものである。#ref(<fig-cause>)\(d) の向きは、0.1~s ごとの平均 $overline(bold(u))$ から $psi = op("atan2")(overline(u)_y, overline(u)_x)$ とした。
]

#[
  #show figure: set block(breakable: true)
  #heading(numbering: none, outlined: false)[付録 B　標準の条件での計算と実測] <app-b>
  本文の#ref(<fig-summary>)の値を#ref(<tab-results>)に示す。標準の条件は、萵苣が推力ファイルをそのまま使う条件、くろっふるが計画の風 3~m/s・射方位 170°・当日に計量した質量、ひばり1 が諸元表の射角 80°・方位 120°、Violet が飛行中の推力と計画の風、CANVAS が飛行中の推力（ずれの校正）と無風、Project-e が計画の風である。種類の「予測」は飛行の記録を使わない計算、「推力は飛行から」は推力だけを機上の加速度計から作った計算、「参考」は exit 3 の結果である。
  #figure(
    table(columns: (auto, auto, auto, auto, auto, auto), align: (left, left, right, right, left, center), stroke: none,
      rule,
      table.header([機体], [手法], [頂点高度 [m]], [実測比], [種類], [exit]),
      mid,
      ..results_cells,
      rule),
    caption: [標準の条件での頂点高度と実測比。各機の 1 行目が実測（m）。† は exit 3（参考）。萵苣の Euler は、制限関数を固定した表と固定しない表の 2 つ。], placement: top) <tab-results>
]

#heading(numbering: none)[付録 C　補足の図] <app-c>
#heading(level: 2, numbering: none)[C.1　推力の記録] <app-c1>
#ref(<fig-thrust>)に推力の記録を示す。(a) は HyperTEK の地上燃焼試験と飛行中の推力、(b) と (c) は推力台の記録である。HyperTEK の 2 機の飛行中の推力は、地上燃焼試験より 1 割ほど小さく、燃焼も早く終わった（(a)）。推力台の記録には、燃焼の後に圧力がないのに力が残り、数分かけて減った（(b)、(c)）。燃焼中にこのずれがどう変わったかは記録にないので、推力ファイルの読み方を幅として計算した（#ref(<fig-spread>)の入力パラメータの幅）。

#figure(image("fig/g05_thrust.pdf", width: 100%), caption: [推力の記録。(a) HyperTEK の地上燃焼試験と飛行中の推力。(b) くろっふる（waffle）の推力台の生の記録と、計算に使った推力ファイル。破線は燃焼後のずれ。(c) ひばり1（castella）の推力台の読み（実線、左の軸。燃焼中は枠の外）とタンク圧（破線、右の軸）。], placement: top) <fig-thrust>

#heading(level: 2, numbering: none)[C.2　空力係数] <app-c2>
#ref(<fig-coeffs>)に、Mach 0.3 での空力係数を手法ごとに示す（定義は付録 #link(<app-a2>)[A.2]）。実測はなく、手法同士の比較である。法線力傾斜はどの機体でも Barrowman が最も小さく、静安定余裕は Barrowman、パネル法、Euler、RANS の順に大きい。軸力係数の手法による差（最小値に対する割合）は機体により 10〜34~% で、後部に段差のある萵苣で最も大きい。

#figure(image("fig/g07_coeffs.pdf", width: 100%), placement: top, caption: [機体ごと、手法ごとの空力係数（Mach 0.3）。(a) 法線力傾斜（迎角 4° の割線）、(b) 発射時の静安定余裕（破線は 1~cal）、(c) 軸力係数（迎角 0、動力なし）。くろっふるの静安定余裕は、当日に計量した重心を使う。]) <fig-coeffs>

#heading(level: 2, numbering: none)[C.3　CANVAS の首振りを再現する計算] <app-c3>
#ref(<fig-cause>)に、CANVAS の首振りを再現する計算と記録を示す。燃焼中だけ働く、機体に固定された横向きのモーメント（約 3〜4~N·m）を、レール離脱後の機軸の仰角の記録に合わせて計算に加えた（この形は記録を見てから選んだ）。この計算は、合わせに使っていない横への振れも記録に近く、頂点は実測の +3〜+7~% となった（(a)〜(c)）。記録から逆算した外乱の向き（(d)、付録 #link(<app-a8>)[A.8]）は、燃焼中は機体がロールしても記録器に対してほぼ一定で、燃焼が終わると変わる。そのため外乱は機体の推力の側にあり、推力軸の傾き、重心のずれ、横向きのベントのどれかと考えられるが、記録では分けられない。

#figure(image("fig/g09_cause.pdf", width: 100%), placement: top, caption: [CANVAS の首振りを再現する計算と記録。(a) 機軸の仰角の変化（レール離脱から）。一定の推力側モーメントはこれだけに合わせた。(b) 打上げ面からの横への振れ（合わせに使っていない）。(c) 高さ（灰色の帯は気圧計）。(d) 記録から逆算した外乱の向き（記録器の軸から、黒丸）。灰色の実線はロール角、灰色の破線は外乱が発射場に固定されていた場合の向き、網掛けは燃焼中。(a)〜(c) の実線は一定のモーメントを Euler とパネル法の空力で 4 通りずつ合わせたもの、破線は離脱直後の一押しと一定の横力を加えた計算、点線は外力を加えない計算。]) <fig-cause>

// the floating figures of appendix C are placed before the references
#place.flush()
#[
  #set text(lang: "en", size: 9pt)
  #set par(leading: 0.8em, spacing: 0.8em)
  #bibliography("refs.bib", title: [参考文献], style: "apj-linked.csl")
]
