# Basic Finner 実測データの出典

Army-Navy Basic Finner（10 口径の円すい・円柱に矩形フィン 4 枚）の実測データを、IgnisYeet の空力手法（部品積み上げ法、パネル法、CFD の Euler と RANS、6 自由度の減衰とロールの項）の妥当性確認に使う。
この節は、使ったデータの出典、読み取り方、信頼性をまとめる。

* `measured.csv`：実測値（1 行 1 量の縦長の形式）
* `geometry.json`：形状、基準量、質量特性、試験条件
* `barrowman_panel_vs_measured.csv`：部品積み上げ法とパネル法の値と実測値の比較（下の「部品積み上げ法とパネル法の比較」）
* `cna_decomposition.csv`：超音速の CNα の内訳。部品積み上げ法、パネル法、文献の線形理論の積み上げと実測値（下の「CNα と CX0 の内訳」）
* `protocol.json`：結果を実測値と比べる規約。比べる係数の定義、評価する Mach 数、群ごとの有効迎角、確率誤差の扱い、開発用と評価用の Mach 数の分け方（下の「評価規約」）
* `heldout_unseal_log.csv`：評価用の Mach 数の結果を見た記録（時刻、理由、入力ファイルの sha256）
* `single_fits.csv`：6 自由度の単発の当てはめ（Table VIII）の CNα。25 発について、Table IX の群への割り当てを付けた（下の「単発の当てはめの CNα」）
* `info_rules.json`：評価規約に含まれない参考の列（`info_` で始まる列）の規則（下の「参考の列」）
* `cfd_rans.csv`、`cfd_rans_evaluation.csv`：RANS の計算のケースごとの値と、それをこの規約で採点した出力（参考の列を含む）。`cfd_euler.csv`、`mesh_check.csv`：Euler の計算とメッシュの確認。`summary_vs_measured.csv`：手法ごとの値と実測値の比較。どれも `doc/scripts/basic_finner_cfd.py`（採点は `basic_finner_evaluate.py`）が作り、作った入力を各ファイルの見出しに書いてある

ページ番号は、断りのない限り PDF のページ（スキャンの通し番号）である。

## 使った出典

### [D97] Dupuis & Hathaway, DREV-TM-9703（1997）— 主たる出典

* A. D. Dupuis and W. Hathaway, "Aeroballistic Range Tests of the Basic Finner Reference Projectile at Supersonic Velocities", DREV-TM-9703, Defence Research Establishment Valcartier, August 1997. Unlimited distribution. DTIC ADA636861.
* 入手先：DTIC の PDF（https://apps.dtic.mil/sti/tr/pdf/ADA636861.pdf ）は自動取得を拒否するので、Internet Archive の写し（https://web.archive.org/web/2020/https://apps.dtic.mil/dtic/tr/fulltext/u2/a636861.pdf 、153 ページ。https://archive.org/details/DTIC_ADA636861 にも同じ報告書がある）を使った。
* 内容：DREV の弾道射場での自由飛行試験 26 発（データは 25 発）。Mach 1.05 から 4.47、長さ基準の Reynolds 数 7.0e6 から 3.0e7（Table V）。フィンのカント 0、2、4 deg（Table III）。線形理論（Table VI、VII）と 6 自由度の最尤法（単発 Table VIII、複数発の同時当てはめ Table IX）で係数を求めている。
* 使った表：
  * Table IX（p. 48、49）：6 自由度の複数発同時当てはめ。8 つの Mach 数（1.077、1.293、1.832、2.375、2.718、3.147、3.734、4.300）について CX0、CX2、CNα、Cmα、Cmα3、CmαM、Cmq、Cnpα、Clp、CXM。表の値をそのまま写し、PDF の画像と突き合わせて確かめた。括弧内の確率誤差（%）は `probable_error_pct`、`(*)`（その当てはめで固定した値）は `held_fixed = 1` にした。
  * Table VIII（p. 44–47）：6 自由度の単発の当てはめ（25 発）。CNα、その確率誤差、固定値かどうかだけを `single_fits.csv` に写した。PDF のページ画像から読んで確かめた。
  * Table VII（p. 43）：線形理論の単発の値（CD0、CDSQ、CNα、Cmα、Cmq、Cnpα）。ロールの当てはめはカントのモーメントを含まないので、この表の Clp は報告書自身が無意味としている（Sec. 5.1）。そのため Clp は写していない。
  * Table I（p. 36）、Table II（p. 37）、Table V（p. 41）、Fig. 2（p. 53）、Sec. 3.1（p. 16）：形状、質量特性、射場の条件（`geometry.json`）。
* 基準：直径 d = 30 mm、基準面積 πd²/4、CNα と Cmα は 1/rad とした。報告書はこの 3 つを書いていない（d の公称値は Table I と Fig. 2 にあり、供試体ごとの直径は Table II で 29.746 から 29.979 mm）。ピッチと Magnus のモーメントの基準点は「長さの 55 %（5.50 口径）」（Sec. 5.2、p. 22）。報告書が 5.50 口径を挙げているのはこの 2 つのモーメントだけで、Cmq、Cmα3、CmαM に同じ基準点を使うのは拡張である（`measured.csv` の `ref_point_cal`）。
* 減衰の無次元化：報告書は Cmq と Clp の角速度の無次元化（qd/V か qd/(2V) か）を書いていない。`measured.csv` では qd/(2V)、pd/(2V) とした。根拠は次の 2 つである。
  1. Franzmann ら（[F22]）は、この報告書の続編 [D02] の自由飛行の Cmq + Cmα̇ を、qD/(2V∞) で無次元化した自分の風洞の値と同じ軸に（重心の換算だけをして）描き、両者の大きさが一致している（−300 から −440）。
  2. Regan の風洞の Clp（[R64]、下の換算）が、pd/(2V) の Clp として Table IX の値と 10 % 程度で一致する。pd/V なら 2 倍ずれる。
  この点は推定であり、`normalization` の列に `[inferred]` と書いた。
* Cmq の列は自由飛行の同定なので Cmq + Cmα̇ の和である（射場のデータでは両者を分けられない）。
* 注意点：
  * Mach 1.832、2.375、2.718、3.147 の群では、CX0 を発ごとに解いた（Sec. 5.2、p. 23）。表の群の値には `(*)` が付いている。Table VII の CD0 の群ごとの平均にほぼ一致する。Mach 1.832 は 3 発 0.593、0.596、0.565 の平均 0.5847 で、表の 0.585 に一致する。Mach 2.375、2.718、3.147 は平均が 0.4823、0.4300、0.3710 で、表の 0.484、0.435、0.373 より約 0.35 から 1.15 % 小さい。
  * Table IX の CX は迎角 0 の軸力係数 CX0 で（記号表 p. 12）、射程で平均した全抗力 CD に入るヨーの抗力は含まない。Table VII（p. 43）の CD は 25 発すべてで CD0 + CDSQ × DBSQ × (π/180)² に 0.001 以内で一致し（DA95030121 は 0.297 + 11.881 × 17.0 × (π/180)² ≈ 0.3585 で、表の CD は 0.359）、CX2 は Table IX の別の列にある（p. 48、49）。
  * CX2 は Mach 3.734 の群だけで当てはめられている（2.129、確率誤差 9 %）。ほかの 7 つの群は固定値（Mach 1.077 から 3.147 と 4.300 の順に 6.5、6.5、4.3、3.3、2.9、2.5、2.0）である（`held_fixed = 1`）。報告書の本文（Sec. 5.2、p. 23）は、CX2 が複数発の当てはめでよく決まると書いている。
  * 群の Mach 数は群の発の射程中央の Mach 数の平均である。群の中での Mach 数の変化は CmαM と CXM で表されている。
  * DA13、DA22、DA23（DA95030613、DA95030622、DA95031523）は線形理論で歳差運動が減衰しない（Sec. 5.1、7.0。カントによる回転と Magnus の不安定）。`measured.csv` の Table VII の行に注記した。
  * 6 自由度の Cmq は Mach 2.4 の群が傾向から外れる（Sec. 5.3）。Cmq の確率誤差は 1 から 6 %、発ごとのばらつきは 20 % 程度ある。
  * 遷音速のピーク（Mach 1.25 付近）は試験で捉えていない（Sec. 5.3）。
  * DA14（約 1520 m/s）はフィンが融けてデータがない。DA01 と DA11 にもわずかな融損の疑いがある（Sec. 5.2）。Mach 4.3 の群は DA95031523 と DA95030111 で、DA01（DA95030101）は含まない。
* 確率誤差：報告書は probable error を定義していない。50 % の範囲か標準偏差かも書かれていない。表 VIII、IX は係数ごとの括弧内の値を「その係数の確率誤差」として % で示すだけで（p. 22–23）、整数に丸めて印字している。0 は 0.5 % 未満と読んだ。印字のまま使い、標準偏差には換算しない。
* 信頼性：Table IX の主要な係数（CX0、CNα、Cmα、Clp）は確率誤差 0 から 4 %。著者らは BRL の射場の値（MacAllister 1955、Nicolaides & Bolz 1952）と比べて「よく一致する」としている（Sec. 6.0、Fig. 17）。独立な風洞の値（[SG60] Fig. 29。目で読んで Mach 2.0–2.5 で CNα ≈ 10、Mach 1.6 で約 13）とも合う。

### [R64] Regan, NAVORD Report 6652（1964）— ロール減衰

* F. J. Regan, "Roll Damping Moment Measurements for the Basic Finner at Subsonic and Supersonic Speeds", NAVORD Report 6652 (Aerodynamics Research Report 59), U.S. Naval Ordnance Laboratory, White Oak, 20 March 1964. DTIC AD0600975（https://archive.org/details/DTIC_AD0600975 ）。
* 内容：NOL の風洞での回転減衰（spin decay）試験。迎角 0 の Clp を Mach 0.22、0.77 と 1.53 から 4.81 の 8 点で、迎角の影響を Mach 0.22、0.77、2.54、4.10 で測っている。
* 使った表：Table 2（p. 17）、迎角 0 の超音速の Clp（最大、最小、平均。50–150 rps で 10 rps ごと）。PDF の画像で値を確かめた（OCR では 1.53 の最大値と 4.81 の最大値が読み違えられていた）。
* 定義（p. 6、SYMBOLS）：Cl = L / (q Ap b n)、Clp = ∂Cl/∂(pb/(2V))。Ap はフィン 1 枚の面積、b はフィンのスパン、n はフィンの数。表の値は大きさ（正）で書かれている。
* 換算：b を全幅 3 口径（「overall span of three calibers」、p. 8）、Ap = 1 口径²、n = 4 とすると、d と πd²/4 を基準にした pd/(2V) あたりの Clp は Regan の値の n Ap b² / (S d²) = 144/π ≈ 45.84 倍（符号は負）になる。b を 1 枚のスパン（1 口径）とすると 5.09 倍になり、[D97] の値と 4 倍以上ずれる。全幅とした換算は [D97] と 10 % 程度で合う（Mach 2.03 で 19.3 に対し Mach 1.832 の 22.35、Mach 2.375 の 18.31）ので、全幅と判断した。`measured.csv` には原表の値（`Clp_regan`）と換算した値（`Clp`）の両方を置いた。最大値と最小値の幅の半分を平均値に対する % で `probable_error_pct` に入れた。
* 迎角 0 の亜音速（Mach 0.22、0.77）の Clp と迎角の影響は図（Fig. 3–7）にしかない。今回は読み取っていない。
* 信頼性：風洞の値は自由飛行の値よりわずかに小さく、迎角とともに大きくなると著者は述べている（p. 13）。軸受けの摩擦は、測定部を真空にした回転減衰を風袋として差し引いている（p. 11、12）。

## 図だけにあり、今回は数値にしていない出典

* [SG60] I. Shantz and R. T. Groves, "Dynamic and Static Stability Measurements of the Basic Finner at Supersonic Speeds", NAVORD Report 4516, U.S. Naval Ordnance Laboratory, 14 January 1960. DTIC AD0245560（https://archive.org/details/DTIC_AD0245560 ）。NOL の超音速風洞 No. 1。静的な CNα、Cmα、xcp（Mach 1.58–3.86）、Cmq + Cmα̇（Mach 1.58–3.24、重心 5 口径と 6 口径）。値は Fig. 16–30 の図だけで表はない。図には BRL の射場の値も重ねてある。必要になれば Fig. 26（Cmα）、Fig. 29（CNα）、Fig. 30（xcp）を読み取れる（読み取りの誤差は CNα で ±0.5 程度の見込み）。
* [F22] C. Franzmann, F. Leopold and C. Mundt, "Low-Interference Wind Tunnel Measurement Technique for Pitch Damping Coefficients at Transonic and Low Supersonic Mach Numbers", Aerospace 9(2):51, 2022, doi:10.3390/aerospace9020051（オープンアクセス）。ISL の風洞（ワイヤ懸垂、D = 20 mm）で Cmq + Cmα̇ を Mach 0.6–2.0（亜音速を含む）で測っている。値は Fig. 10、11 の図だけ（表は試験条件の Table 1 だけ）。qD/(2V∞) で無次元化している。
* [B24] I. Bunescu, M.-G. Stoican and M.-V. Hothazie, "Experimental Determination of Pitch Damping Coefficient Using Free Oscillation Method", Aerospace 11(7):579, 2024, doi:10.3390/aerospace11070579（オープンアクセス）。INCAS の風洞（D = 60 mm）、Mach 0.4–3.5、回転中心 5.5 口径と 6.1 口径。結果は図だけ。
* [BS14] A. Bhagwandin and J. Sahu, "Numerical Prediction of Pitch Damping Stability Derivatives for Finned Projectiles", Journal of Spacecraft and Rockets 51(5), 2014, doi:10.2514/1.A32734。CFD（RANS）と [D02] の自由飛行・風洞の値の比較の図。入手していない（有料）。
* S. M. Murman, AIAA Paper 2007-0074：CFD の動的微係数の論文（依頼で名前の挙がったもの）。入手・確認していない。
* Kiceniuk（Caltech Hydrodynamics Laboratory Report E-73.3, 1957、DTIC AD0142815）と Caltech の水洞の静的な力（1957、DTIC AD0146516）：水中（非圧縮）の試験。スキャンの質が悪く OCR では読めない。図だけ。

## 入手できなかった出典

* [D02] A. D. Dupuis, "Aeroballistic Range and Wind Tunnel Tests of the Basic Finner Reference Projectile from Subsonic to High Supersonic Velocities", DRDC Valcartier TM 2002-136, October 2002。亜音速から Mach 4.5 までの射場と風洞の値を含む、この模型の最も網羅的な報告書である。DTIC、DRDC の公開リポジトリ、Internet Archive のいずれでも本文を見つけられなかった。**亜音速の静的な係数（CNα、Cmα、CX0）の表はこの報告書にしかなく、今回のデータには亜音速の静的な値がない。** 入手するには、DRDC の Canadian Defence Information Database（https://cradpdf.drdc-rddc.gc.ca/ ）で報告書番号を検索するか、DRDC Valcartier の図書室に請求する。
* L. C. MacAllister, "The Aerodynamic Properties of a Simple Non-Rolling Finned Cone-Cylinder Configuration Between Mach Numbers 1.0 and 2.5", BRL Report No. 934, 1955。BRL の射場の元の値。見つけられなかった（[D97] Fig. 17 と [SG60] の図に重ねてある）。
* H. Murthy, "Subsonic and Transonic Roll Damping Measurement on Basic Finner", Journal of Spacecraft and Rockets 19(1):86–87, 1982。亜音速の Clp。有料で入手していない。

## 評価規約（`protocol.json`）

モデルの結果を Table IX と比べる規約を、数値と式で `protocol.json` に固定した。
`doc/scripts/basic_finner_evaluate.py` は、この規約で IgnisYeet の係数表と CFD の結果を採点する。
規約は次のとおりである。

* 係数：CNα と Cmα は 1/rad で、d = 30 mm、S = πd²/4、5.50 口径（0.165 m）まわり。xcp は 5.50 − Cmα/CNα（機首先端からの口径数）で、モデルでも実測でも同じ式で求める。CX0 は迎角 0、動力なしの全軸力で、ベースの抗力を含む。
* Mach 数：Table IX の群の Mach 数（1.077、1.293、1.832、2.375、2.718、3.147、3.734、4.300）そのもので評価し、Mach 方向には補間しない。1.08 や 1.29 のように丸めた Mach 数の結果は受け付けない（許容は 1e-3）。Mach 数が 0.01 ずれると Cmα は最大 1.2 % 動く。
* 有効迎角：群ごとに α_eff = √DBSQ とする。DBSQ は Table IX の群の平均二乗迎角（p. 48、49 の DBSQ の列。`measured.csv` には写していない）で、0.9、1.5、0.7、1.0、1.9、1.3、10.1、10.2 deg²。α_eff は 0.949、1.225、0.837、1.000、1.378、1.140、3.178、3.194 deg になる。
* モデル側：迎角 0 を原点とする奇関数の 3 次式 CN(α) = aα + bα³ を、迎角 4 deg 以下の正の迎角の値に当てはめる（Cm も同様）。2 点なら厳密に通り、3 点以上なら最小二乗である。CNα = CN(α_eff)/α_eff、Cmα = Cm(α_eff)/α_eff（α は rad）とする。正の迎角が 1 点だけのときは、その点の割線を使い、印を付ける。
* 実測側：CNα は表の値である（CNα3 は全群で 0 に固定されているので、割線に等しい）。Cmα は Cmα + Cmα3 sin²α_eff である（Cmα3 を当てはめたのは Mach 3.734 と 4.300 の群だけで、ほかは 0 に固定）。CX0 は表の値である。
* 差：100 (モデル − 実測)/|実測| [%]。各点に、その係数の実測の確率誤差を並べる。確率誤差が 1 % を超える点には、1 % の比較には測定の分解能が足りないという印（below data resolution for 1 %）を付ける。xcp には確率誤差がないので、CNα と Cmα の確率誤差が独立であるとして、そこから求める。CX0 の確率誤差は Mach 1.832 から 3.147 の群にない。
* 開発用と評価用：開発用の Mach 数は 1.293、2.375、3.734。評価用の Mach 数 1.077、1.832、2.718、3.147、4.300 は、設定を固定するまで結果を見ない。採点は既定で開発用だけを出し、評価用には「封印」と表示する。評価用を出すには理由を添えて明示し、その記録が `heldout_unseal_log.csv` に残る。同じ実験と同じ再構成 CAD の中での分割であり、独立な検証ではない。
* 収束：値の元になるケースのどれかが収束していないとき、その値は無効（invalid）とし、差は示すが「1 % 以内」の数に入れない。収束していないとは、`cfd_cases.csv` の `status` が `converged` でない、`rans_verdict` が `stalled` か `limit_cycle` である、または `convergence` の列があってその値が `converged` でない、のいずれかである。失敗したケースは値を作らない。`alpha_mode = "mirror"` の実行では、正負の迎角の両方のケースがこの規則に入る（規約 1.1.0）。
* 入力の形：係数表（`aero_table.csv` と付随ファイル）、CFD の実行のケースの表（`cfd_cases.csv`）、保存した Euler の要約（`cfd_euler.csv`）を読む。`cfd_cases.csv` は行から形を判断し、出力の見出しに示す。`alpha_mode = "mirror"` の実行の正負の迎角のケースだけの表では、CN とノーズまわりのモーメントの奇関数の部分（正負の差の半分）と、CA の偶関数の部分（和の半分）を作って使う。正負を合わせた行があればその行を、正の迎角のケースだけの表（`single` と `offset`）ではその値を使う。

有効迎角の取り方は、報告書の記述ではなく、次の確認から導いた解釈である。

* Mach 3.6 より上の 6 発で、Table VII（線形理論）の Cmα は、Table IX の Cmα + CmαM·(M − M_群) + Cmα3·δ²_rms と 3 % 以内で一致する（−0.6、−2.9、+0.3、+2.3、−0.7、−2.7 %）。δ²_rms = DBSQ (π/180)² である。単発の Cmα が、平均二乗迎角での割線のように振る舞っている。
* 報告書は、CNα と Cmα がどの迎角の値かを書いていない。DBSQ が α² の平均か sin²α の平均かも書いていない（この範囲では差は 1 % 未満）。

取り方が違えば、比べる CNα と Cmα が変わる。Cmα3 を当てはめた Mach 3.734 と 4.300 では数 % 動く。

評価の出力に付く参考の列（下の「参考の列」）は、評価規約に含まれない。

## 単発の当てはめの CNα（`single_fits.csv`）

Table VIII（p. 44–47）の 25 発の CNα を、群の平均との比較のために写した。列は、出典、表、PDF のページ、発（`shot`）、発の Mach 数（`mach`）、フィンのカント [deg]（`cant_deg`）、CNα（`cna`）、確率誤差 [%]、固定値かどうか（`held_fixed`）、Table IX の群の Mach 数（`group_mach`）、注記である。

* 値：PDF のページ画像から読み、確かめた。確率誤差は表の括弧内の値のうち CNα の列のものである。CNα に `(*)` が付いている 5 発（DA95022230、DA95021529、DA95021308、DA95020916、DA95030603）は、その当てはめで CNα を固定した値なので、確率誤差を空欄にし、`held_fixed = 1` とした。
* カント：報告書は発ごとのカントを一覧にしていない。発の番号の下 2 桁を供試体の番号（A01 から A30）とし（報告書の本文での DA13、DA22、DA23、DA01、DA11 の呼び方と同じ）、Table III（p. 38）の供試体ごとの平均カント（A01 から A10 が約 0、A11 から A19 が約 2、A21 から A30 が約 4 deg）と、Table IV（p. 39、40）の公称カントの並びに従って 0、2、4 deg とした。Table IV に載る供試体ごとの射程中央の Mach 数は、25 発すべてで Table VIII の Mach 数と 0.007 以内で一致する。この対応は推定である。
* 群：`group_mach` は、`protocol.json` の群ごとの発の一覧と同じである。どの群にも入らない 2 発は空欄にした。DA95030622 は、ロールの係数が遷音速の傾向の極端にあるとして複数発の当てはめから外された（p. 23）。DA95030101 は、共振の状態で飛んだと考えられるので外された（p. 23）。群の Mach 数は、群の発の Mach 数の平均（固定値の発を含む）に 0.0005 以内で一致する。

群の参考値は、Mach 2.375、2.718、3.147、3.734、4.300 の群について、群の発のうち当てはめた CNα（`held_fixed = 0`）の算術平均とする。固定値は当てはめた値ではないので平均に入れない。ほかの群には参考値を定義しない。Mach 1.832 の群は、当てはめた発が DA95021318 の 1 発だけなので平均にならない。Mach 1.077 と 1.293 の群は当てはめた発が 2 発ずつあるが、平均が群の Mach 数での値にならないので定義しない。Mach 1.293 の群では、当てはめた 2 発が Mach 1.254 から 1.332 にまたがり、CNα が 18.81 と 16.29 で 14 % 開いている。Mach 1.077 の群では、当てはめた 2 発が Mach 1.056 と 1.058 にあり、群の Mach 数 1.077 は固定値の発（Mach 1.116）を含めた平均で決まっている。発はそれぞれの Mach 数にあるので、平均に入れた発の Mach 数の平均を併記する。固定値を除くと、この Mach 数は群の Mach 数からずれる（Mach 3.147 で 3.207、Mach 2.718 で 2.702）。

## 参考の列（`info_rules.json`）

評価の出力には、`protocol.json` の列の後ろに、`info_` で始まる列と「information」の節が付く。これらは測定値を見た後に読んだ値で、評価規約（1.1.0）の一部ではない。合否にも「1 % 以内」の点数にも使わない。規約の列と点数は、これらに依存しない。規則は `info_rules.json` にあり、次の 4 つである。

1. 迎角への依存：CNα と Cmα について、CFD の奇関数の 3 次式から、α_eff = 0 の接線（3 次式の 1 次の係数）、0.7 α_eff、α_eff（規約の値）、1.4 α_eff の値を出し、それぞれ同じ迎角での実測値との差を [%] で示す。実測値は、CNα が表の値、Cmα が Cmα + Cmα3 sin²α である。α = 0 では印字された Cmα になるので、Cmα3 を当てはめた Mach 3.734 と 4.300 では接線どうしの比較になる。CFD は 4 deg まで解いている。解いた最大の迎角を超える迎角の値は外挿せず、空欄にする。解いた迎角が 1 つだけのときは、迎角への依存を出せない。
2. 単発の当てはめの平均：CNα を、上の群の平均（`single_fits.csv`。Mach 2.375、2.718、3.147、3.734、4.300 の群）と比べた差を示す。ほかの群は空欄で、理由を添える。規約の参考値は、Table IX の複数発の当てはめの値のままである。
3. xcp の不確かさ：規約の xcp の確率誤差は、CNα と Cmα の確率誤差が独立だとして求める。参考として、共分散が分からないときの値を示す。xcp = 5.50 − B/A（A = CNα、B = Cmα）の不確かさは、u_x² = u_B²/A² + B²u_A²/A⁴ − 2B/A³ Cov(A, B) である。独立（Cov = 0）の値と、|Cov| ≤ u_A u_B の範囲で最大になる相関での値 u_x = u_B/|A| + |B|u_A/A² を、口径数と、5.50 口径の基準点から圧力中心までの腕 |B/A| に対する % で示す。確率誤差は印字のまま使い、0 は 0 とする（そのため下限になる）。印字された 0 を 0.5 % とした値も並べる。Table IX の Cmα の確率誤差はすべて印字が 0 なので、印字のままでは共分散の項がなく、独立の値と最大の相関の値は等しい。
4. 見込みの合否：CNα、Cmα、CX0 は、Mach 数ごとに |e| + U ≤ 1 % かつ U ≤ 0.5 % のとき pass、満たさないとき fail とする。e は規約の差 [%] である。xcp は口径数で、許容を 0.01 |xcp の実測値|（口径）とし、U をその半分以下とする。U は、測定の不確かさと数値の不確かさの二乗和の平方根である。測定の不確かさは、印字された確率誤差から求める。報告書は probable error を定義していない（上の「確率誤差」）。この評価では、確率誤差を、真値がその幅の中に 50 % の確率で入る半幅（正規分布の 0.6745σ）という慣例の意味に採る。拡張した不確かさは U = 2.9652 × 確率誤差で、2.9652 = 2/0.6745 は 2σ（正規分布で 95.45 % の範囲）にあたる。印字された値は印字のまま使う。ただし 0 は 0.5 % 未満の意味なので、上限の 0.5 % を使う。1 と印字された値は 1 % を使うが、実際は 0.5 から 1.5 % の間なので、上限ではない。上限として扱うのは 0 だけである。xcp は共分散が分からないので、最大の相関での値を使う。数値の不確かさは、入力が与えたときだけ使う。評価器が読む入力の形式（係数表、CFD の事例ファイル、Euler の要約）は、どれも数値の不確かさを持たない。収束していない必須の計算がある、モデルの値がない、不確かさが分からない（確率誤差がない。CX0 の Mach 1.832 から 3.147 の群。数値の不確かさがない）、U が上限を超える、のいずれかのときは not_demonstrated（示せていない）とする。数値の不確かさを推定して補うことはしない。Table IX の確率誤差だけで、CNα は U が 2.97 から 11.9 %、印字が 0 の Cmα と CX0 は U が 1.48 % になり、どれも上限 0.5 % を超える。

出力の列は、`info_a0_*`、`info_lo_*`、`info_hi_*`（α_eff = 0、0.7 α_eff、1.4 α_eff の値と差）、`info_single_*`（平均、発数、平均の Mach 数、差）、`info_xcp_u_*`（xcp の不確かさ。口径数と腕に対する %）、`info_status`、`info_status_reason`、`info_notes` である。評価用の Mach 数が封印されている間は、その行の参考の列は空である。

## 部品積み上げ法とパネル法の比較（Mach 1.08–4.30）

`barrowman_panel_vs_measured.csv` は、`examples/basic_finner/basic_finner.toml` で作った係数表（迎角 0）を Table IX の Mach 数で線形補間し、実測値と並べたものである。`doc/scripts/basic_finner_compare.py` が作る（量の定義はスクリプトの説明にある）。
「extracted」は STL から抽出したフィン、「exactfins」は `rocket.fin_override` で寸法を図面どおり（根元と先端の翼弦 30 mm、スパン 30 mm、後退 0、厚さ 2.4 mm、前縁 270 mm）にしたものである。
Cmα は 0.165 m まわり、xcp は口径、Cmq は減衰の和の重心まわりの値 −2K/d²、「Cmq+lag」はそれに遅れの和の項 4(x_cg L₀ − L₁)/d²（見かけの質量の遅れと対流の回転の項。飛翔計算が加える）を足した値である。

Mach 1.83–4.30 での傾向は次のとおりである（「小さい」「大きい」は大きさの比較）。

* CNα：部品積み上げ法が実測より 20–35 % 小さい。パネル法は extracted で 18–34 %、exactfins で 16–31 % 小さい。Mach 1.08、1.29 では部品積み上げ法が 31 % 小さく、パネル法は extracted で 19–20 %、exactfins で 29–45 % 小さい。
* xcp：部品積み上げ法は −0.5 から +2.4 %、パネル法は +1 から +4 %（後ろ寄り）。Cmα は CNα の不足を受けて、部品積み上げ法で 21–37 %、パネル法で 12–28 % 小さい。
* CX0：部品積み上げ法が 19–30 %（extracted）、19–30 %（exactfins）小さく、パネル法が 21–30 %（extracted）、10–19 %（exactfins）小さい。後縁の底面の項は、extracted も exactfins も後縁の厚さ 2.4 mm で求める。
* Clp：Mach 1.8–3.2 で −8 から +6 %、Mach 3.7、4.3 で 13–15 % 小さい。Mach 1.08、1.29 では 45–92 % 大きい（ロール項はどちらの手法も部品積み上げ法の値）。
* Cmq + Cmα̇：減衰の和だけでは 21–39 % 小さく、遅れの項を足すと部品積み上げ法で −14 から +8 %、パネル法で −17 から +9 %（`diff_pct` は (モデル − 実測)/|実測|。負の係数では正が「大きさが小さい」）。

## CNα と CX0 の内訳（Mach 1.8–4.3）

部品積み上げ法とパネル法の CNα は `cna_decomposition.csv` にもある。
STL から抽出したフィンは図面の寸法（根元と先端の翼弦 30 mm、スパン 30 mm、後退 0、前縁 270 mm）になり、厚さは断面の中央値 1.3 mm、後縁の厚さは図面と同じ 2.4 mm である。

### CNα

基準面積 S = πd²/4、β = √(M² − 1)。フィンは 1 × 1 口径（S_fin/S = 4/π = 1.273）、r/(s + r) = 1/3、十字形の 4 枚のうちピッチで効く 2 枚分（N/2 = 2）。

* 部品積み上げ法（`aero.method = "barrowman"`）：CNα = 2 + 2 (4/β)(1 − 1/(2βA)) (S_fin/S)(1 + r/(s + r))、A = 2s²/S_fin = 2。
  ノーズは細長体の 2、フィンは Ackeret の傾きに一つの自由な翼端の損失を掛け、Barrowman の胴体干渉係数を掛ける。
  Mach 2 で 2 + 5.03 × 1.333 = 8.71、Mach 3 で 6.38。実装はこの式どおりである（単体テスト `basic_finner_supersonic_cna_is_the_linear_theory_build_up`）。
  依頼の手計算（2 + 2 × 4/β × S_fin/S × K、K ≈ 1.3–1.4 で約 10）との差は、翼端の損失（Mach 2 で 0.856）である。
* 文献の線形理論の積み上げ（`textbook` の列）：次の項を足す。
  * 胴体：半頂角 10° の円すいと円筒で全長 10 口径（Basic Finner の胴体そのもの）の CNα を、Sherer, NASA TN D-3578（1966）Fig. 31 の Sims の特性曲線法の曲線から読んだ（読み取りの誤差 ±0.03。Mach 1.5 で 2.31、2.0 で 2.58、2.4 で 2.78、2.8 で 2.98、3.2 で 3.13、3.6 で 3.27、4.0 で 3.41。4.3 は外挿で 3.52）。細長体の 2 との差は円筒部の揚力である。
  * フィンの厚み：くさび断面（半角 δ = atan(1.2/30) = 2.29°）の 2 次の Busemann の揚力傾斜 2K₁ + 4K₂δ と平板の 2K₁ の比（K₁ = 2/β、K₂ = ((γ+1)M⁴ − 4β²)/(2β⁴)）。Mach 1.832 で 1.097、4.3 で 1.205。厳密な斜め衝撃波と膨張波で解いた値との差は 1.2 % 以内である。両面が後ろへ開くくさびなので、前後で打ち消さない。
  * K_W(B)：細長体理論の値（Pitts, Nielsen, Kaattari, NACA Report 1307）で、τ = 1/3 で 1.284。Barrowman の 1 + τ = 1.333 は、フィンのスパン方向の吹き上げ 1 + r²/y² の平均に等しく、K_W(B) に近い。
  * K_B(W)（後部の胴体なし）：平面の模型で、フィンの根元の前縁から出る Mach 円すいの内側の胴体の延長面に、圧力差の (1/π) arccos(βy/x) 倍（y は根元からの距離）がかかるとして積分した。βd > c なので反対側のフィンの円すいとは重ならない。Mach 2 で 0.107、4.3 で 0.040（細長体理論の 0.49 よりずっと小さい）。
  * textbook = 胴体 + フィン（Ackeret と翼端の損失）× 厚み × (K_W(B) + K_B(W))。
* 結果（実測に対する差）：部品積み上げ法 −20 から −35 %、パネル法 −18 から −34 %、文献の線形理論の積み上げ −6 から −13 %。
  部品積み上げ法との差（Mach 2 で 8.71 に対し 10.29）は、胴体の円筒部の揚力（+0.58）、干渉の係数（K_W(B) + K_B(W) = 1.391 と 1.333 の差、+0.29）、フィンの厚み（+0.71）である。
  残りの 6–13 % は線形理論の外（フィンと胴体の接合部と翼端の非線形の三次元の効果、粘性）で、Euler の CFD で確かめる必要がある。
* Mach 1.08、1.29 は β s < c/2 に近く（翼端の Mach 円すいが根元に届く）、上の線形理論の式は使えないので内訳に入れていない。
  実測の CNα はこの範囲で 18.3–18.5 と高く、部品積み上げ法の遷音速の補間（12.7）は 31 % 小さい。パネル法は 14.9（Mach 1.08、遷音速の帯の補間）と 14.6（Mach 1.29、胴体の吹き上げの重み 0.70）である。
* パネル法の超音速は、フィンのパネルに胴体の吹き上げ（円筒のまわりの二次元のポテンシャル流）を入れた局所傾斜法である。K_B(W) と胴体の円筒部の揚力は含まず、フィン断面は両凸（くさびの厚みの項は前後で打ち消す）なので、値は部品積み上げ法と 1–3 % しか違わない。

### CX0（Mach 2）

| 項 | 部品積み上げ法（STL のフィン、t = 1.3 mm、後縁の厚さ 2.4 mm） | 文献の値 |
|---|---|---|
| 摩擦（Re = 1.4 × 10⁷、乱流） | 0.099 | 約 0.10（Van Driest II でも同程度） |
| ノーズの造波抗力 | 0.112 | 0.098（Taylor–Maccoll の 10° の円すいの表面圧力） |
| 胴体の底面 | 0.125（0.25/M） | 0.185（フィンが底面にある機体の自由飛行の底面圧力係数 −0.185。Barrowman 1967 Fig. 4-8） |
| フィン後縁の底面 | 0.051（軸対称の式、後縁の厚さ 2.4 mm） | 0.079（二次元の底面の式 (1 − 0.52M^−1.19)/M² = 0.193、後縁の厚さ 2.4 mm） |
| フィンのくさびの造波抗力 | 0（とがった前縁の項がない） | 0.019（各面 C_p = 2δ/β） |
| 合計 | 0.387 | 0.481 |

実測は 0.554（Mach 1.832 と 2.375 の間の補間）。文献の値を足しても 13 % 小さく、残りは底面の圧力（フィンと胴体の底面が一つの剥離域になる）の不確かさが大きい。
部品積み上げ法の不足（−30 %）の主な項は、胴体の底面（−0.06）、フィン後縁の底面（−0.03。軸対称の式）、くさびの造波抗力（−0.02）である。

### Clp（Mach 1.08、1.29）

部品積み上げ法のロール減衰は、フィンの法線力傾斜から作るストリップ理論で、Clp はフィンの CNα に比例する。
実測では、Mach 1.08 で Clp/CNα_fin（CNα_fin は CNα から胴体の約 2.2–2.5 を引いた値）が Mach 1.83 の半分程度に下がる（ピッチの CNα は上がり、ロール減衰は下がる）ので、Mach 1.08、1.29 で Clp が 45–91 % 大きく出る。
翼端の損失を荷重に一様に掛けるストリップ理論は、翼端の Mach 円すいがフィン全体を覆う低い超音速で、外側（減衰への寄与が r² で大きい）の荷重の低下を表さない。手法の限界である。

## 文献の BibTeX（doc/source/references.bib への追加案）

```bibtex
@techreport{dupuis1997basicfinner,
  author      = {Dupuis, Alain D. and Hathaway, Wayne},
  title       = {Aeroballistic Range Tests of the Basic Finner Reference Projectile at Supersonic Velocities},
  institution = {Defence Research Establishment Valcartier},
  address     = {Valcartier, Qu{\'e}bec, Canada},
  type        = {Technical Memorandum},
  number      = {DREV-TM-9703},
  year        = {1997},
  month       = aug,
  note        = {DTIC ADA636861}
}

@techreport{regan1964rolldamping,
  author      = {Regan, Frank J.},
  title       = {Roll Damping Moment Measurements for the Basic Finner at Subsonic and Supersonic Speeds},
  institution = {U.S. Naval Ordnance Laboratory},
  address     = {White Oak, Maryland},
  type        = {NAVORD Report},
  number      = {6652},
  year        = {1964},
  month       = mar,
  note        = {Aerodynamics Research Report 59, DTIC AD0600975}
}

@techreport{shantz1960basicfinner,
  author      = {Shantz, Irving and Groves, Robert T.},
  title       = {Dynamic and Static Stability Measurements of the Basic Finner at Supersonic Speeds},
  institution = {U.S. Naval Ordnance Laboratory},
  address     = {White Oak, Maryland},
  type        = {NAVORD Report},
  number      = {4516},
  year        = {1960},
  month       = jan,
  note        = {DTIC AD0245560}
}

@techreport{dupuis2002basicfinner,
  author      = {Dupuis, Alain D.},
  title       = {Aeroballistic Range and Wind Tunnel Tests of the Basic Finner Reference Projectile from Subsonic to High Supersonic Velocities},
  institution = {Defence R\&D Canada -- Valcartier},
  address     = {Valcartier, Qu{\'e}bec, Canada},
  type        = {Technical Memorandum},
  number      = {DRDC Valcartier TM 2002-136},
  year        = {2002},
  month       = oct
}

@article{franzmann2022pitchdamping,
  author  = {Franzmann, Christian and Leopold, Friedrich and Mundt, Christian},
  title   = {Low-Interference Wind Tunnel Measurement Technique for Pitch Damping Coefficients at Transonic and Low Supersonic Mach Numbers},
  journal = {Aerospace},
  volume  = {9},
  number  = {2},
  pages   = {51},
  year    = {2022},
  doi     = {10.3390/aerospace9020051}
}

@article{bunescu2024pitchdamping,
  author  = {Bunescu, Ionu{\c{t}} and Stoican, Mih{\u{a}}i{\c{t}}{\u{a}}-Gilbert and Hothazie, Mihai-Vl{\u{a}}du{\c{t}}},
  title   = {Experimental Determination of Pitch Damping Coefficient Using Free Oscillation Method},
  journal = {Aerospace},
  volume  = {11},
  number  = {7},
  pages   = {579},
  year    = {2024},
  doi     = {10.3390/aerospace11070579}
}

@article{bhagwandin2014pitchdamping,
  author  = {Bhagwandin, V. A. and Sahu, J.},
  title   = {Numerical Prediction of Pitch Damping Stability Derivatives for Finned Projectiles},
  journal = {Journal of Spacecraft and Rockets},
  volume  = {51},
  number  = {5},
  year    = {2014},
  doi     = {10.2514/1.A32734}
}
```

`bhagwandin2014pitchdamping` は本文を入手していない。巻・号（51(5)）は追加の前に DOI で確かめる。
