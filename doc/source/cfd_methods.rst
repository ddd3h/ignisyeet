.. _page-theory-cfd-coefficients:

CFD の係数表
============

CFD の解は、Mach 数、迎角、横滑り角の点ごとの力とモーメントである。飛翔計算が読むのは、これを規則的な格子に並べた係数表なので、点から表を作る段階にも、結果を左右する取り決めがある。
迎角の正負をどう扱うか、CFD が与えない項を何で補うか、解いた範囲の外をどうつなぐかである。
解く条件の選び方は :ref:`page-theory-cfd-choose` で述べる。

.. _sec-cfd-supplied:

CFD の値とモデルの値
--------------------

係数表の各量が、CFD の解から来るか、部品積み上げ法（またはパネル法）のモデルから来るかを :numref:`fig-cfd-supplied` に示す。
CFD の解から得るのは、法線力 :math:`C_N`、圧力中心 :math:`x_{cp}`、軸力の圧力抗力（造波）である。横滑りを解けば横力 :math:`C_Y` とヨーモーメント :math:`C_n` も CFD から得る。
RANS ではこれに摩擦抗力が加わり（粗さの増分だけはモデル）、底面抗力は ``rans_base`` で CFD かモデルかを選ぶ。
Euler では摩擦抗力と底面抗力をモデルで補い（フェアリングの面は力に入れない）、フィン縁の抗力は、縁の面が壁面にある ``stl`` と ``step`` では CFD、``panel_mesh`` ではモデルである（RANS の ``panel_mesh`` は設定の縁の増分を足し、``step`` は CFD で、``stl`` は使えない）。
後端の段の抗力はどの壁面でも CFD で、絞ったボートテールの剥離による抗力は Euler ではモデルである。
ロール減衰 :math:`C_{lp}` は、Euler で ``roll_damping`` を指定したときだけ CFD で、ほかはモデルである。ピッチ・ヨー減衰 :math:`C_{mq}`、:math:`C_{nr}` は傾きと重心が CFD で、ばらつきはモデルである。
ロールのカント強制 :math:`C_{l\delta}` と、解いた迎角と横滑り角の外側はモデルで、ロールとピッチ・ヨーの交差する微係数はどの手法にもない。
モデルで補った量の精度は、部品積み上げ法の精度である。

.. _fig-cfd-supplied:

.. figure:: /_generated/tikz/cfd_supplied.*
   :width: 90%

   CFD の解から得る量とモデルで補う量（上）と、迎角の軸上の区分（下）。見るところは、解いた最大の迎角 :math:`\alpha_e` の先でモデルの値へつなぐことと、モデルで補う量の精度は部品積み上げ法の精度になることである。

迎角とケース行列
----------------

.. _sec-cfd-alpha-mode:

迎角の扱い
~~~~~~~~~~

``alpha_mode`` は、迎角の正負と :math:`\alpha=0` での非対称性の扱いを決める。
非構造のメッシュで解いた法線力 :math:`f(\alpha)` は、真の奇関数 :math:`f_{odd}(\alpha)` に、正負の迎角で同じ値だけ現れる数値的なずれ :math:`c_0` が足されたものになりうる（:math:`f(\pm\alpha)=\pm f_{odd}+c_0`）。
:numref:`fig-alpha-mode` は、三つの値がこのずれ :math:`c_0` をどう扱うかを示す。

.. _fig-alpha-mode:

.. figure:: /_generated/tikz/alpha_mode_schematic.*
   :width: 100%

   ``alpha_mode`` の三つの値。青の破線は :math:`f(\alpha)=f_{odd}+c_0`、橙は係数として使う量である。
   見るところは、``mirror`` は正負の両方を解いて :math:`c_0` を打ち消し、``offset`` は :math:`\alpha=0` の解で引き、``single`` は何もしないことである。

``"mirror"``\ （既定）
   各正の迎角を負の迎角でも解いて :math:`c_0` を打ち消す（:math:`z` 対称メッシュのときは鏡像なので解かない）。負の迎角のケースが収束することが前提である。
``"offset"``
   設定した迎角と :math:`\alpha=0` だけを解き、:math:`\alpha=0` の法線力とモーメントを引く。ずれが全迎角で同じ大きさであることが前提である。
``"single"``
   設定した迎角だけを解き、結果をそのまま使う。形状とメッシュが対称で、:math:`\alpha=0` で法線力が 0 になることが前提である。

形状が鏡映対称でない（ランチラグなど）とき、または片側の迎角だけ解きたいときは、既定の ``"mirror"`` から変える。
``"mirror"`` では、各正の迎角 :math:`\alpha` について、:math:`+\alpha` と :math:`-\alpha` の結果から

.. math::
   :label: eq-cfd-mirror

   C_N=\frac{C_N(+\alpha)-C_N(-\alpha)}{2},\qquad
   m=\frac{m(+\alpha)-m(-\alpha)}{2},\qquad
   C_A=\frac{C_A(+\alpha)+C_A(-\alpha)}{2}

を使う。:math:`m=C_N x_{cp}` はノーズ周りのモーメント（長さの次元）である。:math:`c_0` は :eq:`eq-cfd-mirror` の差で打ち消される。
片方の迎角の解が得られなかったときは、もう一方に :math:`\alpha=0` の値をずれの推定値として使う。
:math:`\alpha=0` の解の軸力 :math:`C_A` だけを使い、その法線力とモーメント（真値は 0）は、計算で現れた非対称性として報告に記録される。
``"offset"`` では、:math:`\alpha=0` の値を :math:`C_N^{(0)},m^{(0)}` として

.. math::
   :label: eq-cfd-offset

   C_N=C_N(\alpha)-C_N^{(0)},\qquad m=m(\alpha)-m^{(0)}

とする。``z_mirror_mesh`` が有効なとき、:math:`-\alpha` の解は :math:`+\alpha` の解の鏡像なので、``"mirror"`` の組合せは :math:`+\alpha` の結果に一致する。
:math:`\alpha=0` のずれは 0 になり、負の迎角の計算は不要になる。

一般表では、``"mirror"`` と ``"offset"`` のどちらでも、:math:`\alpha=\beta=0` の横力、法線力、ピッチとヨーのモーメント（:math:`C_Y,C_Z,C_m,C_n`）を全点から引く（:ref:`sec-cfd-general`）。
ロールモーメント :math:`C_l` は、鏡映対称な形状でだけ引く。鏡映対称でない形状では、カントしたフィンのロールの強制力なので残す。
鏡映対称でない形状では、その細部が :math:`\alpha=\beta=0` で生む小さな力も一緒に引かれる。``"single"`` では、形状の対称性で 0 にならない成分がそのまま残る。

.. _sec-cfd-choose-matrix:

ケース行列
~~~~~~~~~~

``machs``、``alphas_deg``、``betas_deg`` の組合せがケースの行列である。既定は、Mach 数 0.3、0.6、0.8、0.95、1.1、1.3、1.6、2.0、2.5、3.0 の 10 点と、迎角 0、2、4、8、12、16° の 6 点で、横滑り角は 0 だけである。
迎角は 0 を含む必要があり、横滑り角は 0 から始める。

* **Mach 数**\ ：飛翔が通る Mach 数の範囲を覆う。解いた最小と最大の Mach 数の外では、係数表は外挿せず端の値で一定になり、警告が出る。遷音速（:math:`M\approx0.8`\ 〜\ 1.2）は係数の変化が大きいので、この帯に点を置く。
* **迎角**\ ：飛翔で到達する迎角の上限まで解く。解いた最大の迎角 :math:`\alpha_e` の先は、その 2 倍（上限 90°）まで部品積み上げ法の値へなめらかにつなぐ（:eq:`eq-cfd-beyond`）。
* **ケース数**\ ：:math:`n_\alpha` 個の正の迎角と :math:`n_\beta` 個の正の横滑り角を指定したとき、1 つの Mach 数の ``"none"`` のケース数は :math:`(2n_\alpha+1)(2n_\beta+1)` である。対称性を使えば、解かない符号が減る（:ref:`sec-cfd-stl-symmetry`）。``roll_damping`` は Mach 数ごとに 2 ケースを足す。

ケースの並び順は、Mach 数が小さい順、各 Mach 数の中で横滑り角、その中で迎角である。
付属の ``examples/sample_cfd.toml`` は 12 ケース、``examples/sample_rans.toml`` は :math:`M=0.3,0.8,1.2,2` と :math:`\alpha=0,\pm4,\pm8^\circ` の 20 ケースである。

ロール減衰と横滑りは、必要なときだけ解く。

* ``roll_damping = true`` にすると、各 Mach 数で :math:`\alpha=\beta=0`、:math:`\hat p=\pm` ``roll_rate_hat`` の 2 ケースを、機体が回る流れとして全領域で解く（:ref:`sec-cfd-sideslip`）。Euler だけで使える。2 ケースの差からロール減衰微係数 :math:`C_{lp}` を求め、係数表に入れる（:ref:`sec-cfd-roll-post`）。差を取るので、フィンのカントや非対称による回転なしのずれは打ち消される。指定しないときの :math:`C_{lp}` は部品積み上げ法の値である。
* ``betas_deg`` に 0 以外を入れると横力 :math:`C_Y` とヨーモーメント :math:`C_n` が CFD から得られるが、係数表が一般表になり、ケースが増える。

.. _sec-cfd-table-kind:

係数表の種類
~~~~~~~~~~~~

CFD が作る係数表には、軸対称表と一般表（6 成分、:ref:`sec-aero-coeff6`）の二種類がある。次のどれかのとき、一般表になる。

* ``surface = "stl"`` か ``"step"`` である。
* ``shape_symmetry`` が ``"pitch_plane"`` か ``"none"`` と明示されている。
* ``betas_deg`` に 0 以外がある。

それ以外は軸対称表で、ロール減衰だけを解いた場合も軸対称表である。
一般表は、:math:`C_X,C_Y,C_Z,C_l,C_m,C_n` を (M, α, β) の関数として持つ 6 成分の準定常空力の表である（:ref:`sec-aero-table`）。
迎角は :math:`-180^\circ` から :math:`180^\circ`、横滑り角は :math:`-90^\circ` から :math:`90^\circ` の格子で、解いた範囲の外はモデルの値で埋める（:ref:`sec-cfd-region-outside`）。

解から係数へ
------------

.. _sec-cfd-post:

SU2 の係数から機体軸の係数へ
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

機体はメッシュに固定されているので、SU2 の力の係数 :math:`C_{Fx},C_{Fz}` はそのまま機体軸の係数である。

.. math::
   :label: eq-cfd-body

   C_N=C_{Fz},\qquad C_A^{\mathrm{CFD}}=C_{Fx},\qquad m=C_N\,x_{cp}=-C_{My}\,d

SU2 はモーメントを :math:`\bm{M}=\bm{r}\times\bm{F}` で計算するので、その :math:`y` 成分は :math:`zF_x-xF_z` である。
ノーズ先端から後方 :math:`x_{cp}` に働く正の法線力は負の :math:`C_{My}` を与える。圧力中心は

.. math::
   :label: eq-cfd-xcp

   x_{cp}=\frac{m}{C_N}=-\frac{C_{My}\,d}{C_N}

である。:math:`|C_N|` が小さいときは定義しない。:math:`C_L,C_D` しか得られないときは、自由流の方向で回転して :math:`C_{Fx}=C_D\cos\alpha-C_L\sin\alpha`、:math:`C_{Fz}=C_D\sin\alpha+C_L\cos\alpha` とする。

.. _sec-cfd-body6:

6 成分の係数
~~~~~~~~~~~~

横滑りやロールを解くときは、SU2 の 6 成分の力とモーメントの係数 :math:`C_{Fx},C_{Fy},C_{Fz},C_{Mx},C_{My},C_{Mz}` を使う。
CFD の座標は機体座標を :math:`y` まわりに 180 度回したもの（:math:`\mathrm{diag}(-1,1,-1)`）で、モーメントは軸性ベクトルなので、機体軸の係数（:eq:`eq-coeff-6`）は

.. math::
   :label: eq-cfd-body6

   C_X=-C_{Fx},\quad C_Y=C_{Fy},\quad C_Z=-C_{Fz},\qquad
   C_l=-C_{Mx},\quad C_m=C_{My},\quad C_n=-C_{Mz}

となる。力は :math:`qS`、モーメントはノーズ先端まわりで :math:`qSd` で無次元化している。
:eq:`eq-cfd-body` との関係は、:math:`C_Z=-C_N`、:math:`C_m=x_{cp}C_Z/d` である（:eq:`eq-coeff-6-axisym`）。
半領域の解では、:math:`y=0` の対称面が半分の機体の圧力を受けるので、:math:`C_Y,C_l,C_n` は対称面による見かけの値である。機体は :math:`y=0` について対称なので、半領域のケースではこれらを 0 にする。
鏡映の像は、:math:`z\to-z` で :math:`(\alpha,\beta)\to(-\alpha,\beta)` となり :math:`C_Z,C_l,C_m` の符号が変わる。
:math:`y\to-y` では :math:`(\alpha,\beta)\to(\alpha,-\beta)` となり :math:`C_Y,C_l,C_n` の符号が変わる。

軸力
~~~~

軸力 :math:`C_A` は、CFD が供給しない項を部品積み上げ法で補う。
:math:`\alpha`・Mach 数ごとの CFD の軸力 :math:`C_A^{\mathrm{CFD}}` に、:eq:`eq-cd0` の成分のうち CFD が与えない項を、迎角の補正 :math:`f(\alpha)`\ （:eq:`eq-ca-alpha`）をかけて足す。

* **Euler**\ ：CFD は圧力による抗力（造波抗力）だけを与える。底面は力の積分から外してあるので、

  .. math::
     :label: eq-cfd-ca

     C_A=\max\Bigl(C_A^{\mathrm{CFD}}+f(\alpha)\bigl(C_{D,f}+C_{D,\mathrm{base}}+C_{D,\mathrm{fin}}+C_{D,\mathrm{bt}}+C_{D,\mathrm{extra}}\bigr),\,0\Bigr)

  である。足すのは摩擦、底面、フィン縁（丸い前縁と四角い後縁）、ボートテール、追加抗力で、ノーズの圧力抗力 :math:`C_{D,\mathrm{nose}}` は **含めない**\ （CFD が与えるため）。
  力の積分から外す ``base`` の境界は機体の後端 :math:`x=L` の面だけなので、後端の手前で細くなる段の面は CFD の壁面にある。
  そこで、部品積み上げ法が段とみなす急な絞り（:ref:`page-theory-barrowman` のボートテールの式で :math:`\gamma<1`、面の傾きが 26.6° より急）では、段の面の圧力は :math:`C_A^{\mathrm{CFD}}` に入っているので、ボートテールの項 :math:`C_{D,\mathrm{bt}}` を足さない（足すと二重に数える）。
  :math:`\gamma\ge1` の絞ったボートテールでは、Euler の解は剥離しない流れで、モデルの項（剥離による抗力）を足す。
  ``surface = "stl"`` と ``"step"`` では、フィンの前縁と後縁の面が CFD の壁面にあり、その圧力抗力は :math:`C_A^{\mathrm{CFD}}` にすでに入っているので、フィン縁の項 :math:`C_{D,\mathrm{fin}}` を足さない（足すと二重に数える）。
  ``panel_mesh`` の形状は、抽出した厚みのフィンを作り直すので、この項を足す。
  ``"stl"`` と ``"step"`` で、フィンの後縁が底面にそろっている（根元と翼端の後縁がどちらも底面の平面 :math:`x=L` から :math:`10^{-4}L` 以内にある）と、後縁の面は ``base`` の境界に入って力に積分されない。その底面抗力を次の項で足す。

  .. math::
     :label: eq-cfd-te-flush

     C_{D,\mathrm{TE,flush}}=\frac{C_{D,\mathrm{base}}(M)\,n\,b\,t_{te}}{S_{\mathrm{ref}}}

  ここで :math:`C_{D,\mathrm{base}}(M)` は部品積み上げ法の底面抗力係数、:math:`n` はフィンの枚数、:math:`b` はスパン、:math:`t_{te}` は抽出した後縁の厚さ（後縁の面の周方向の幅。``rocket.fin_override.te_thickness`` で上書きできる）である。
  :math:`n\,b\,t_{te}` は、底面と一つの面になった後縁の面の面積にあたる。Basic Finner（くさび断面、後縁の厚さ 2.4 mm、厚さの中央値 1.35 mm）では 288 mm\ :sup:`2` で、図面の後縁の面（4 × 30 mm × 2.4 mm）に等しい。
  この項は :eq:`eq-cfd-ca` の和に入れ、``rocket.fin_te = "tapered"`` のとき、後縁が底面から内側にあるとき、``panel_mesh`` のときは 0 である。後縁がとがったフィンでは後縁の厚さが 0 に近く、項も 0 に近い。後縁の面の幅は、スパン方向に一定とみなす。燃焼中の値では、底面の項に、ノズル出口の面積を除いた底面積を使う。

* **RANS**\ ：壁面の軸力 :math:`C_{Fx}(\mathrm{wall})` は、圧力と摩擦、フィンの縁とボートテールの力を含む。底面の項は ``rans_base`` で選び、

  .. math::
     :label: eq-cfd-ca-rans

     C_A=\max\Bigl(C_{Fx}(\mathrm{wall})+C_{A,\mathrm{base}}+f(\alpha)\bigl(C_{D,\mathrm{extra}}+\Delta C_{D,\mathrm{rough}}+\Delta C_{D,\mathrm{fin}}\bigr),\,0\Bigr),\qquad
     C_{A,\mathrm{base}}=\begin{cases}f(\alpha)\,C_{D,\mathrm{base}} & (\text{rans\_base = model})\\ C_{Fx}(\mathrm{base}) & (\text{rans\_base = cfd})\end{cases}

  とする。``"model"`` は部品積み上げ法の底面抗力（燃焼中はノズル出口の面積を除いた底面積）、``"cfd"`` は RANS が平らな底面に積分した力である。
  ``"model"`` で後縁がそろっていれば、:eq:`eq-cfd-te-flush` を :math:`f(\alpha)` をかけて足す。``"cfd"`` では足さない（後縁の面は ``base`` の力に入っている）。
  ``"cfd"`` の燃焼中の値は、ノズル出口の面積にかかる底面圧力の寄与を引く。
  RANS の壁は滑らかなので、設定の粗さの効果を、部品積み上げ法の粗い壁と滑らかな壁の摩擦の差として足す。:math:`C_{D,f}` は粗さ :math:`k_s` の摩擦（:eq:`eq-cd0`）、:math:`c_f` は摩擦係数の式で、同じ Reynolds 数での比を使い、

  .. math::
     :label: eq-cfd-rans-rough

     \Delta C_{D,\mathrm{rough}}=C_{D,f}\Bigl(1-\frac{c_f(Re,M,0)}{c_f(Re,M,k_s/L)}\Bigr)

  とする（粗さ 0 なら 0）。
  作り直した形状（``panel_mesh``）では、フィンの前縁と後縁を弦長の割合 :math:`e=0.02` で鈍くしてあり（:ref:`sec-cfd-rebuild`）、その縁の面の厚さは最大の厚さの :math:`4e(1-e)=7.8` % である。
  設定の縁（``fin_le``、``fin_te``）の抗力は縁の面の幅に比例するとして、部品積み上げ法のフィン縁の項 :math:`C_{D,\mathrm{fin}}` から、鈍くした縁の面が持つ分（壁面の力に入るものとして）を引いて

  .. math::
     :label: eq-cfd-rans-fin

     \Delta C_{D,\mathrm{fin}}=C_{D,\mathrm{fin}}\bigl(1-4e(1-e)\bigr)

  を足す。ここで鈍くした縁が壁面に持つ分（:math:`4e(1-e)` を掛ける項）は、後縁についても厚さ :math:`t` から求め、設定の後縁の項は後縁の厚さ :math:`t_{te}` から求める。後縁の厚さが :math:`t` に等しいフィン（平板）では上の式のとおりで、後縁がとがったフィンでは後縁の項の分だけ小さくなる（増分は 0 より小さくならない）。
  ただし、根元と翼端の後縁が底面の平面にあるときは、鈍くした後縁の面は ``base`` の境界に入り、壁面の力には入らない。
  ``rans_base = "model"`` ではその力を使わないので、引いた後縁の分（フィンの厚さでの後縁の項の :math:`4e(1-e)=7.8` %）だけ、表の軸力が小さくなる（:ref:`sec-lim-cfd`）。``"cfd"`` ではその力が底面の力に入っているので、差し引きは合う。
  ``surface = "step"`` では縁の面が CFD の壁面にあるので :math:`\Delta C_{D,\mathrm{fin}}=0` である。
  どちらの増分もモデルによる補正で、CFD の解ではない。部品積み上げ法の摩擦とボートテールの項は足さない。

亜音速の Euler では、CFD の軸力の理論値は 0（d'Alembert のパラドックス）である。実際の値は小さな負の数（サンプル機体の迎角 0〜8° で :math:`-0.01` から :math:`-0.05`）になり、そのまま合計に入る。

.. _sec-cfd-base-check:

底面抗力の出どころと CFD の底面の力
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RANS の係数表の底面の項 :math:`C_{A,\mathrm{base}}`\ （:eq:`eq-cfd-ca-rans`）には二つの出どころがあり、それぞれラベルが付く。

* ``rans_base = "model"``\ （既定）：部品積み上げ法の底面抗力（モデルの底面抗力）。``stl`` と ``step`` で後縁がそろっていれば、後縁の面の底面抗力（:eq:`eq-cfd-te-flush`）も足す。ラベルは ``model base (default)`` である。
* ``rans_base = "cfd"``\ ：RANS が ``base`` の境界（平らな底面と、底面にそろったフィンの後縁の面）に積分した力 :math:`C_{Fx}(\mathrm{base})`\ （CFD の底面の力）。ラベルは ``CFD base: unqualified cross-check`` である。

どちらを選んでも、RANS の係数表は、解いた Mach 数ごとに、迎角 0、横滑り角 0 のケースの CFD の底面の力を、``base`` の境界と同じ面のモデルの底面抗力（燃焼後）と並べ、その比の差

.. math::
   :label: eq-cfd-base-check

   \delta_{\mathrm{base}}=\frac{C_{Fx}(\mathrm{base})}{C_{A,\mathrm{base}}^{\mathrm{model}}}-1

を記録する。底面の力はどのケースの履歴にもあるので、そのための計算は増えない。
比べるモデルの値 :math:`C_{A,\mathrm{base}}^{\mathrm{model}}` は、部品積み上げ法の底面抗力に、``base`` の境界に入る底面にそろったフィンの後縁の面の底面抗力を足した値である。
``stl`` と ``step`` では実際の後縁の面（:eq:`eq-cfd-te-flush`）、作り直した形状（``panel_mesh``）では鈍くした後縁の面（幅は厚さの :math:`4e(1-e)` 倍。:ref:`sec-cfd-rebuild`）で、根元と翼端の後縁が底面の平面にあるときだけ足す。
どちらも、設定の後縁が切り落とし（``rocket.fin_te = "square"``）のときの値である。
これはモデルどうしの相互比較で、どちらが正しいかは決めない。CFD の底面の力は、どの条件のもとでも適格性を確認していない相互比較の値（``CFD base: unqualified cross-check``）で、適格性を確認したものとして扱う状態はない。
``rans_base = "cfd"`` を選んでも、表の底面抗力がこのラベルの値になるだけで、値の意味は変わらない。

記録は、係数表の付随ファイルの ``provenance`` の ``cfd.base``\ （:ref:`sec-file-sidecar`）と ``cfd_report.json`` の ``base_crosscheck``\ （:ref:`sec-file-cfd-report`）にある。
``ignisyeet aero`` は ``Base drag`` の行にラベルと Mach 数ごとの CFD の底面の力と差を示し、``ignisyeet report`` の HTML も同じ記録を示す。
飛翔と落下分散の結果の ``aero_quality`` の ``base`` にもラベルが写る（:ref:`sec-aero-quality`）。
``"cfd"`` の係数表では、表を作るときに :ref:`IY-F548 <IY-F548>` が、その表で飛翔を計算するときに :ref:`IY-O553 <IY-O553>` が出る。
``aero_drag_cfd.csv`` では、``"model"`` の表の底面抗力は ``base`` と ``fin_te_base`` の列の和（後縁の面の底面抗力が ``fin_te_base``）で、``"cfd"`` ではどちらの列も 0 である（CFD の底面の力は ``ca_cfd`` に含まれる。:ref:`sec-file-drag-cfd`）。

CFD の底面の力は、近い後流のメッシュと、乱流モデルの圧縮性の補正に左右される。
Basic Finner の係数表を、近い後流の箱（:ref:`sec-cfd-wake-box`）を置かずに作った実行と置いて作った実行で比べると、迎角 0 の CFD の底面の力は、箱を置くと、両方の実行で迎角 0 のケースが収束した :math:`M=1.077`、1.293、2.718 で 12.0、13.3、8.6 % 小さくなる（最大は :math:`M=1.293`。この 3 つの Mach 数では、箱を置いた実行の翼端の縁のメッシュが gmsh の作り直しでできたので、壁面のメッシュもわずかに違う）。
どちらかの実行で迎角 0 のケースが停滞した :math:`M=1.832`、2.375、3.147、3.734、4.3 では 11.7、10.8、5.8、5.5、3.6 % で、停滞したケースの値は窓の平均である。
同じ配置の箱で上限をさらに 1.5 分の 1 にした別のメッシュでは、迎角 0 の底面の力の変化は収束したケースどうしで 0.14 % 以下だが、もう一段細かくすると :math:`M=1.293` で 0.60 %、:math:`M=2.375` で 0.89 %（停滞したケース）変わり、上限を細かくするほど小さくなるとは限らない（:ref:`sec-cfd-wake-box`）。
近い後流を細かくしたメッシュで乱流モデルを変えたときの差（Spalart-Allmaras モデル、その圧縮性の補正を加えた変種、SST の間の幅）は、:math:`M=2.375`、2.718、3.147、3.734、4.3 の五つの Mach 数で 1.4〜2.7 %、:math:`M=1.293` で 5.5 % である。
:math:`M=1.077` では調べておらず、:math:`M=1.832` では SST の計算が終わらず決まっていない。
:numref:`fig-cfd-base-crosscheck` は、この二つの実行の CFD の底面の力をモデルの底面抗力と比べたものである。
CFD の底面の力はモデルの底面抗力より大きく、差は Mach 数とともに小さくなる。差は、箱を置かない実行では :math:`M=1.077` の 142 % から :math:`M=4.3` の 14 % まで、箱を置いた実行では 113 % から 9.9 % まで下がる（:math:`M=4.3` はどちらの実行でも停滞したケースの値。停滞したケースの Mach 数は図の白抜きの点）。
この不確かさは、係数表に残るほかの数値の不確かさとともに :ref:`sec-lim-cfd-open` にまとめてある。

.. _fig-cfd-base-crosscheck:

.. figure:: /_generated/plots/cfd_base_crosscheck.*
   :width: 95%

   Basic Finner の CFD の底面の力 :math:`C_{Fx}(\mathrm{base})` とモデルの底面抗力（左）と、その差 :math:`\delta_{\mathrm{base}}`\ （右。:eq:`eq-cfd-base-check`）。RANS、半領域、CAD のモデルの壁面、``wall_size`` 1.5 mm、``yplus`` 1、フィンの翼端の縁を細かくした既定のメッシュ、迎角 0。
   8 つの Mach 数の係数表を、近い後流の箱を置かずに作った実行と、``wake_refinement = true`` で作った実行の値である。どちらも 1 回の計算である。
   モデルの底面抗力は、IgnisYeet が抽出した形状から求めた値（:math:`0.25/M` に、底面積と後縁の面の面積の和の基準面積に対する比 1.408 を掛けた値）で、二つの実行で同じである。
   白抜きの点は、その実行で迎角 0 のケースの収束の分類が ``stalled`` の Mach 数で、その値は窓の平均で、定常な値とは限らない（:ref:`sec-lim-cfd-open`）。停滞する Mach 数は二つのメッシュで違う。データは ``doc/data/cfd/base_crosscheck.csv``。
   見るところは、CFD の底面の力が近い後流のメッシュで変わることと、どちらのメッシュでもモデルの底面抗力との差が低い Mach 数ほど大きいことである。

**1 回の計算で確かめる条件。** 係数表の記録は、Mach 数ごとに次の 5 つの条件の結果を持つ。結果は ``pass``\ （満たす）、``fail``\ （満たさない）、``n/a``\ （その Mach 数や形状には当てはまらない）、``not_evaluated``\ （当てはまるが、その計算では確かめられない）のいずれかである。

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - 条件
     - 内容
   * - ``converged``
     - その Mach 数の迎角 0 のケース（横滑り角のすべて。ロール減衰のケースは除く）がすべて収束している。収束の分類（:ref:`sec-cfd-int-classification`）、``cfd_cases.csv`` の ``status``、RANS の判定 ``rans_verdict`` のすべてが ``converged`` のときに満たす。``stalled``、``unfinished``、失敗したケースがあれば満たさない
   * - ``wake_refined``
     - その Mach 数のメッシュに近い後流の箱がある（:ref:`sec-cfd-wake-box`）。``wake_refinement = false`` のときと、底面の平面がなくて箱を置かなかったときは満たさない
   * - ``love_band``
     - 迎角 0、横滑り角 0 のケースの底面の円（``base`` の境界のうち、重心が底面の半径の内側にある要素）の圧力係数の面積平均の絶対値 :math:`|\overline{C_p}|` が、公表された底面圧力の帯 :math:`[C_{p,\mathrm{lo}},\,C_{p,\mathrm{hi}}]`\ （:numref:`tbl-cfd-base-band`）の中にある。帯は Mach 数について線形に補間する。Mach 1.0〜4.5 の外とボートテールのある機体（帯は円柱の後胴の値である）では ``n/a``、表面の出力が読めないときは ``not_evaluated`` である
   * - ``grid_sensitivity``
     - 近い後流のメッシュを変えたときの底面の力の変化。1 回の計算にはメッシュが 1 つしかないので、常に ``not_evaluated`` である
   * - ``closure_sensitivity``
     - 乱流モデルを変えたときの底面の力の変化。1 回の計算には乱流モデルが 1 つしかないので、常に ``not_evaluated`` である

公表された底面圧力の帯（:numref:`tbl-cfd-base-band`）は、乱流境界層の回転体の底面圧力の測定から作った幅の広い目安である。
下端は Love のフィンなしの胴体の曲線 :cite:`love1953` から読み取りの許容を引いた値、上端は厚いフィンの付いた胴体の曲線 :cite:`love1957` に許容を足した値で、許容は Mach 2.0 までで 0.012、それより上で 0.006、Mach 1.4 未満ではさらに 0.02 である。
フィンの付いた胴体の曲線は Mach 3.0 で終わるので、それより上の行（Mach 3.147 以上）の上端は Mach 3.0 での比（フィンなしの値の 1.30 倍）で延ばした外挿である。
帯は行の間を線形に補間するので、Mach 2.718 より上の帯は外挿の行に依存し、記録には外挿の印が付く。表の最初の行（Mach 1.077）より下と最後の行（Mach 4.3）より上では、端の行の値をそのまま使い、外挿の印を付ける。

.. _tbl-cfd-base-band:

.. list-table:: 公表された底面圧力の帯（底面の円の :math:`|\overline{C_p}|`）
   :header-rows: 1
   :widths: 20 20 20 40

   * - Mach 数
     - 下端
     - 上端
     - 上端の出所
   * - 1.077
     - 0.156
     - 0.332
     - フィン付きの曲線
   * - 1.293
     - 0.1535
     - 0.309
     - フィン付きの曲線
   * - 1.832
     - 0.145
     - 0.240
     - フィン付きの曲線
   * - 2.375
     - 0.1175
     - 0.158
     - フィン付きの曲線
   * - 2.718
     - 0.1025
     - 0.143
     - フィン付きの曲線
   * - 3.147
     - 0.088
     - 0.128
     - 外挿（フィンなしの 1.30 倍）
   * - 3.734
     - 0.066
     - 0.100
     - 外挿（フィンなしの 1.30 倍）
   * - 4.3
     - 0.050
     - 0.079
     - 外挿（フィンなしの 1.30 倍）

たとえば、Basic Finner の係数表を ``wake_refinement = true`` で作った実行（:numref:`fig-cfd-base-crosscheck`）の記録では、``wake_refined`` は 8 つの Mach 数のすべてで ``pass`` である。
``love_band`` は :math:`M=1.293` から 4.3 で ``pass``\ （:math:`M=3.147` 以上は外挿の印つき）、:math:`M=1.077` で ``fail``\ （底面の円の :math:`|\overline{C_p}|` が 0.354 で、上端 0.332 を超える）である。
``converged`` は、迎角 0 のケースが停滞した :math:`M=1.832`、3.147、4.3 で ``fail`` で、ほかの 5 つの Mach 数で ``pass`` である。
``grid_sensitivity`` と ``closure_sensitivity`` は、1 回の計算なのですべての Mach 数で ``not_evaluated`` である。

条件は、CFD の底面の力が適格性を確認していない相互比較の値より悪い理由（近い後流を細かくしていない、収束していない、公表された帯の外にある）を示すもので、どの組み合わせでもラベルは変わらない。
メッシュの感度と乱流モデルの感度は 1 回の計算では分からず、二つの条件が ``not_evaluated`` であることがラベルの理由である。
公表された帯は、フィンの断面や大きさの違う機体の測定から作った目安なので、帯の中にあることは底面の力が正しいことを示さない。
``rans_base = "cfd"`` の表を作るときの :ref:`IY-F548 <IY-F548>` は、満たさない条件と確かめられない条件のある Mach 数を挙げる。

ピッチ・ヨー減衰
~~~~~~~~~~~~~~~~

定常な CFD はピッチ減衰を与えない。そこで :ref:`sec-damping` の和 :math:`S_0,S_1,S_2`\ （:ref:`page-theory-barrowman` の :eq:`eq-body-sums` と同じ定義）は、
部品積み上げ法（パネル法があればその値）の **ばらつき** を残したまま、全体の傾きと重心を CFD の値に取り替える。
モデルの和を :math:`S_k^{m}` として、そのまわりのばらつき（分散）

.. math::
   :label: eq-cfd-var

   \sigma^2=\frac{S_2^m}{S_0^m}-\left(\frac{S_1^m}{S_0^m}\right)^2

を保ち、CFD の :math:`C_{N\alpha}` と小迎角の圧力中心 :math:`x_{cp0}` から

.. math::
   :label: eq-cfd-damp

   S_0=C_{N\alpha},\qquad S_1=C_{N\alpha}\,x_{cp0},\qquad S_2=C_{N\alpha}\bigl(x_{cp0}^2+\sigma^2\bigr)

とする。これらの和から :math:`C_{mq}`、:math:`C_{nr}` が決まる関係は :ref:`sec-aero-damping` にある。CFD が直接与えるのは傾きと重心位置だけである。

係数表の作成
------------

.. _sec-cfd-table-build:

軸対称表
~~~~~~~~

解いた点は不規則な格子（解いた Mach 数と迎角）なので、それを係数表の規則的な格子に埋める。

1. 各 Mach 数の列で、:math:`C_N` とノーズ周りのモーメント :math:`m` は迎角について奇関数とし、原点 :math:`(0,0)` を通る。
   :math:`C_N,m` と CFD の軸力を、迎角について単調な 3 次補間（PCHIP :cite:`fritsch`）する。
   解いた最大の迎角 :math:`\alpha_e` より大きい表の行は、部品積み上げ法へつなぐ（下記）。端の傾きは延長しない。
2. :math:`C_{N\alpha}` と :math:`x_{cp}(\alpha\to0)` は、最小の二つの正の迎角を通る奇関数の 3 次式 :math:`c_1\alpha+c_3\alpha^3` から求める（当てはめた傾き :math:`c_1` が最小の迎角での割線の傾きから 5 割を超えてずれるときは、割線の傾きを使う）。
   :math:`x_{cp0}` は、モーメント :math:`m` に同じ当てはめをした傾きを :math:`C_{N\alpha}` で割った値である。
   手順 1 の :math:`C_N` と :math:`m` の補間は、原点での傾きをこの当てはめの傾きにして始める。
   こうすると、表の :math:`C_{N\alpha}`、迎角 0 の圧力中心 :math:`x_{cp0}`、減衰の和（:eq:`eq-cfd-damp`）と、表の :math:`C_N` と :math:`m` の行が、一つの曲線から求めたものになる。
3. Mach 数の方向にも、各量を係数表の Mach 数の格子に PCHIP で補間する。解いた Mach 数の範囲の外には外挿せず、最小または最大の Mach 数の値で一定とする。
   迎角 0 の圧力中心は、モーメントの傾き :math:`C_{N\alpha}x_{cp0}` と :math:`C_{N\alpha}` をそれぞれ補間した比とする（:math:`|C_{N\alpha}|\le10^{-9}` では :math:`x_{cp0}` を補間する）。
   0 でない迎角の行が、補間したモーメントを補間した :math:`C_N` で割った圧力中心を持つ（:eq:`eq-xcp-interp`）のと同じ扱いで、解いた Mach 数の間でも、迎角 0 の圧力中心と減衰の和が小さい迎角の行と食い違わない。
   途中の Mach 数の列が失敗していれば、両隣の列で補間して埋める。最小または最大の Mach 数の列の失敗は補えず、エラーになる。埋めた値は計算した値ではないので、それに依存するノードは失敗したケースの状態を持つ（:ref:`sec-aero-quality`）。
4. 軸力に上の項を足し、ピッチ減衰の和を取り替える。``roll_damping`` が真のときは、:math:`C_{lp}` も CFD の値（:ref:`sec-cfd-roll-post`）にする。

解いた迎角より大きい範囲には CFD のデータがない。端の傾きを延長した直線は、最後の区間で圧力中心が動く向きに圧力中心を際限なく動かし、大きな迎角で重心より前に出すことがある。
そうなると大きな迎角に見かけの安定な釣り合い（トリム）ができ、頂点のあとの弾道落下が、遅く遠くまで流される落下になる。
そこで、Mach 数の列ごとに、:math:`\alpha_e` での CFD の値（:math:`C_{N,e}`、:math:`x_{cp,e}=m_e/C_{N,e}`、:math:`C_{A,e}`）から部品積み上げ法の値（添字 B）へ移す。
部品積み上げ法のフィンの法線力は大迎角で有界で（:ref:`sec-fin-large-alpha`）、フィンの圧力中心は平面形の図心へ動く。

.. math::
   :label: eq-cfd-beyond

   C_N(\alpha) &= C_{N,B}(\alpha)\,\bigl(1+(r-1)\,w(\alpha)\bigr),\qquad r=\frac{C_{N,e}}{C_{N,B}(\alpha_e)}\\
   x_{cp}(\alpha) &= x_{cp,B}(\alpha)+\bigl(x_{cp,e}-x_{cp,B}(\alpha_e)\bigr)\,w(\alpha)\\
   C_A(\alpha) &= C_{A,e}\,\frac{f(\alpha)}{f(\alpha_e)}

ここで :math:`f` は部品積み上げ法の軸力の迎角の倍率（:eq:`eq-ca-alpha`）、:math:`w` は :math:`\alpha_e` で 1、:math:`\alpha_r=\min(2\alpha_e,\,90^\circ)` で 0 になる、両端の傾きが 0 の 3 次 Hermite 補間で、:math:`\alpha\ge\alpha_r` では 0 である。
:math:`r` が正でないとき（:math:`C_{N,e}` と :math:`C_{N,B}(\alpha_e)` の符号が違う）は、比の代わりに差を使い :math:`C_N=C_{N,B}(\alpha)+(C_{N,e}-C_{N,B}(\alpha_e))\,w(\alpha)` とする。
:math:`x_{cp}` は機体の内側（0 から全長）に制限する。
値は :math:`\alpha_e` で CFD の値に一致し、:math:`\alpha_r` から先は部品積み上げ法の法線力と圧力中心になる（軸力は CFD の水準に部品積み上げ法の形を掛けたもので、:math:`90^\circ` で 0）。
このつなぎは ``extrapolation`` の設定によらない。``extrapolation`` は表に記録され、表の格子の外の引き出しだけに効く（:ref:`sec-aero-interp`）。
``examples/sample_cfd.toml``\ （解く迎角 0、4、8°、``alpha_max_deg = 90``）では、8° から 16° の間でつなぎ、16° から 90° は部品積み上げ法の値になる。

.. _sec-cfd-general:

一般表
~~~~~~

一般表（6 成分、:ref:`sec-aero-coeff6`）になる条件は :ref:`sec-cfd-table-kind` にある。
格子は、迎角が :math:`-180^\circ` から :math:`180^\circ`、横滑り角が :math:`-90^\circ` から :math:`90^\circ` で、どちらも非一様である。:math:`\pm30^\circ` までは 2 度刻み、その外側は 10 度刻み（迎角 61 点、横滑り角 43 点）とする。
Mach 数の刻みは ``general_mach_step``\ （既定 0.1、0 なら ``[aero]`` の ``mach_step``）で、範囲は ``[aero]`` の ``mach_min`` から ``mach_max`` である。
1 つの Mach 数あたり :math:`61\times43` 点で、Mach 数の刻みを粗くするとファイルが小さくなる（ファイルの形式は :ref:`sec-file-general`）。

Mach 数ごとの作り方は次のとおりである。

1. **対称性による補完**\ 。解いた点に、形状の鏡映（:ref:`sec-cfd-body6`）の像を加える。``alpha_mode = "mirror"`` では、同じ :math:`(\alpha,\beta)` に重なるすべての像を平均し、数値的な非対称を消す。
   そうでなければ、解いた点が像より優先される。``"mirror"`` と ``"offset"`` では、:math:`(0,0)` の点の :math:`C_Y,C_Z,C_m,C_n` を、先に全点から引く。
   :math:`C_l` は鏡映対称な形状でだけ引き、鏡映対称でない形状ではカントしたフィンのロールの強制力として残す。
   像のない成分（鏡映対称でない形状のすべて、``"pitch_plane"`` の :math:`C_Z,C_m`）は、この引き算で取り除かれる（:ref:`sec-cfd-val-asym-cause`）。
   そのあとで、形状の対称性から厳密に 0 になる成分を 0 にする。:math:`y=0` について鏡映対称な形状では、:math:`\beta=0` の点の :math:`C_Y,C_l,C_n` を 0 にし、:math:`z=0` についても対称な形状（``"axisymmetric"``）では、さらに :math:`\alpha=0` の点の :math:`C_Z,C_l,C_m` を 0 にする。
   ``"none"`` では解の値をそのまま使う。
2. **CFD の補間**\ 。解いた範囲 :math:`R=[\alpha_{\min},\alpha_{\max}]\times[\beta_{\min},\beta_{\max}]` の中を、各横滑り角で迎角について PCHIP :cite:`fritsch` し、その値を横滑り角について PCHIP する（変数分離）。
3. **モデルで埋める**\ 。:math:`R` の外側は、部品積み上げ法の軸対称表を 6 成分に展開した値 :math:`T`\ （:eq:`eq-coeff-6-axisym`、全迎角 90 度まで）の変化を、:math:`R` の境界の CFD の値に合わせて足す。
   :math:`R` の内側に最も近い点を :math:`(\alpha_c,\beta_c)` として、

   .. math::
      :label: eq-cfd-fill

      C(\alpha,\beta)=F(\alpha_c,\beta_c)+T(\alpha,\beta)-T(\alpha_c,\beta_c)

   とする。境界をまたいで連続である。:math:`R` の内側では :math:`C=F` である。
4. **軸力**\ 。CFD の :math:`C_A^{\mathrm{CFD}}=-F_{C_X}` に、:eq:`eq-cfd-ca` と同じ項を足す。迎角の補正は :math:`(\alpha_c,\beta_c)` の全迎角 :math:`\cos\alpha_t=\cos\alpha\cos\beta` から :math:`\alpha_t'=\min(\alpha_t,\pi-\alpha_t)` で決める。燃焼中と燃焼後の :math:`C_X` が得られる。
5. **Mach 数の方向**\ 。格子の点ごとに、解いた Mach 数の値を PCHIP で補間する。解いた範囲の外は外挿せず、端の値で一定とする（``extrapolation`` にかかわらない）。最小または最大の Mach 数のケースが全部失敗していれば、補えないのでエラーにする。

ピッチとヨーの減衰の和は、零角度の傾きから別々に取り替える。
ピッチは :math:`\beta=0` で、ヨーは :math:`\alpha=0` で、奇関数の 3 次式 :math:`c_1\theta+c_3\theta^3` を最小の二つの正の角度に当てはめて傾きを求め、

.. math::
   :label: eq-cfd-slopes

   \begin{aligned}
   C_{N\alpha}^{q}&=-\frac{\partial C_Z}{\partial\alpha},&\quad
   x_{cp0}^{q}&=d\,\frac{\partial C_m/\partial\alpha}{\partial C_Z/\partial\alpha},\\
   C_{N\alpha}^{r}&=-\frac{\partial C_Y}{\partial\beta},&\quad
   x_{cp0}^{r}&=-d\,\frac{\partial C_n/\partial\beta}{\partial C_Y/\partial\beta}
   \end{aligned}

とする。:eq:`eq-cfd-damp` をピッチ（:math:`S^q`）とヨー（:math:`S^r`）にそれぞれ適用する。
横滑りを解かないときは、ヨーの和をピッチの和に等しくする。ピッチとヨーを別々に求めるので、機体が非対称なときは異なる値になる。

ロールのカント強制 :math:`C_{l\delta}` は、部品積み上げ法の値を使う。
一般表は、表の :math:`C_l` に含まれるカント :math:`\delta_{\mathrm{ref}}` を記録する（:eq:`eq-cl-total`）。
STL モードでは、形状（STL）にカントが含まれているので、:math:`\delta_{\mathrm{ref}}` は設定したフィンのカントである。
カントの影響は :math:`C_l` にすでに入っており、:math:`\delta=\delta_{\mathrm{ref}}` の飛翔では強制項を足さない（二重に数えない）。
``panel_mesh`` は形状にカントがないので、:math:`\delta_{\mathrm{ref}}=0` である。

.. _sec-cfd-region-outside:

CFD の領域の外
~~~~~~~~~~~~~~

一般表の値のうち、解いた迎角と横滑り角の範囲の外側は、CFD の結果ではなくモデルの値である。
解いた範囲 :math:`R` の内側は CFD の補間値で、外側は :eq:`eq-cfd-fill` により境界をまたいで連続につないだモデルの値である。
展開は軸対称な形状のものなので、非対称な形状の :math:`R` の外側では当てにならない。
どこまでが CFD の値かは、実行の報告に出る解いた迎角と横滑り角の最小・最大で確かめる。係数表のファイルには領域の情報は付かない。

Mach 数の方向は異なり、解いた Mach 数の範囲の外は、``extrapolation`` にかかわらず、端の値で一定とする。
表の Mach 数の格子が解いた範囲より広いと、一定になる Mach 数が報告され、警告が出る。
軸対称表では、解いた最大の迎角より大きい行を部品積み上げ法へのつなぎ（:eq:`eq-cfd-beyond`）で埋める。
CFD が与えない項とピッチ・ヨー減衰の和は、部品積み上げ法（またはパネル法）のモデルから補う（:ref:`sec-cfd-post`）。

.. _sec-cfd-roll-post:

ロール減衰微係数
~~~~~~~~~~~~~~~~

回転座標系の 2 ケース（:ref:`sec-cfd-sideslip`）から、Mach 数ごとに

.. math::
   :label: eq-cfd-clp

   C_{lp}=\frac{C_l(+\hat p)-C_l(-\hat p)}{2\,\hat p}

を求める（:math:`C_l=-C_{Mx}`）。差を取るので、カントや非対称による零回転のずれは消える。
次の場合、その Mach 数の値は使わず、部品積み上げ法の :math:`C_{lp}` に替えて、理由を警告として報告する。

* 2 ケースのどちらかが失敗したか、値が有限でない。
* フィンがあるのに :math:`C_{lp}` が正である（ロール減衰は負でなければならない）。
* フィンがあるのに :math:`|C_{lp}|<10^{-6}` である。

表の値は、部品積み上げ法の :math:`C_{lp}(M)` に、使える Mach 数での CFD / 部品積み上げ法の比を PCHIP で補間して（範囲外は端の値で一定）かけた値である（部品積み上げ法の値が 0 に近いときは、CFD の値そのものを補間する）。
使える Mach 数がなければ部品積み上げ法の値になる。報告には、すべての Mach 数が CFD か、解かない（またはすべて不採用）か、混在かが示される。

.. _sec-cfd-flow:

流れ場を見る
------------

係数表の値は、流れ場の積分である。流れ場を見ると、法線力、圧力中心、軸力が壁面のどこから生まれるかがわかる。
サンプル機体の :math:`\alpha=4^\circ`、Euler、``wall_size`` 2 mm（フィンの面 1 mm、142 万セル）、一様流からの開始で解いたときの図を示す。データは ``doc/data/cfd/fields/`` に保存してある。

:numref:`fig-cfd-mach-field` は対称面 :math:`y=0` での Mach 数の分布である。
:math:`M_\infty=0.8` では、ノーズ先端によどみ点（青）があり、ノーズの肩で流れが加速する（橙）。
:math:`M_\infty=2.0` では、ノーズ先端から斜めに広がる青い帯がノーズの衝撃波で、迎角があるので風上側（:math:`z<0`）のほうが強い。フィンの前縁からも衝撃波が出ている。

.. _fig-cfd-mach-field:

.. figure:: /_generated/plots/cfd_mach_field.*
   :width: 100%

   対称面 :math:`y=0` での Mach 数の分布（:math:`\alpha=4^\circ`、上は :math:`M_\infty=0.8`、下は :math:`M_\infty=2.0`）。
   流れは左から右へ向かう。色の中心は一様流の Mach 数で、青が一様流より遅い領域、橙が速い領域を表す。範囲を超える値は端の色で、灰色は機体の内部である。

:numref:`fig-cfd-cp-surface` は壁面の圧力係数 :math:`C_p` の分布で、半モデルの解を :math:`y=0` 面で鏡映して全機を描いた。機体の下側（風上側）から見ている。
ノーズでは風上側の :math:`C_p` が風下側より高く、この差が法線力を生む。
先端から 0.02 から 0.25 m の範囲で、風上側（:math:`z<0`）と風下側（:math:`z>0`）の半分ごとに面積で重み付けした平均は、:math:`M_\infty=0.8` で風上側 :math:`-0.015`、風下側 :math:`-0.069`、:math:`M_\infty=2.0` で風上側 0.104、風下側 0.045 である。
:math:`M_\infty=0.8` では、尾部フェアリングの付け根（底面の縁）で流れが曲がって加速し、環状の負圧ができる（最小で :math:`C_p\approx-0.9`）。

.. _fig-cfd-cp-surface:

.. figure:: /_generated/plots/cfd_cp_surface.*
   :width: 100%

   壁面の圧力係数（:math:`\alpha=4^\circ`、上は :math:`M_\infty=0.8`、下は :math:`M_\infty=2.0`）。左はノーズ、右はフィンと尾部フェアリング。ノーズの風上側と風下側の色の差と、フィンの縁の分布を見る。色の範囲は図ごとに異なる。

これらの図は、係数表の値が壁面の圧力分布を積分した結果であることを示す。法線力は風上側と風下側の圧力差、軸力の圧力抗力はノーズとフィンの前縁の圧力、底面の負圧は Euler では底面抗力のモデルで補う部分に当たる。

適用範囲と精度
--------------

* **解く内容**\ ：定常解を (M, α, β) の点ごとに並べた準定常の表である。角速度に依存する非定常な空力を、すべて表現するものではない。ピッチ・ヨー減衰は傾きと重心だけが CFD で、ばらつきはモデルである。ロールとピッチ・ヨーの交差する微係数は扱わない。
* **Euler**\ ：粘性による摩擦とはく離を含まない。平らな底面は解が定まらないので、``panel_mesh`` では尾部フェアリング、``stl`` と ``step`` では ``base_treatment`` で扱う。底面、摩擦、フィン縁の抗力は経験式による。亜音速の軸力の理論値は 0 で、実際の値は小さな負の数になる。
* **RANS**\ ：``panel_mesh``\ （フィンの配置が :math:`y=0` について対称なときだけ）と ``step`` で使える。SA は一方程式の渦粘性モデルで、付着した流れの摩擦を対象に検証した。底面の後流の圧力、はく離の大きい流れは確かめていない。
* **一般表と領域の外**\ ：解いた迎角と横滑り角の外側はモデルの値で、非対称な形状ではあてにならない。軸対称表は、解いた最大の迎角の 2 倍（上限 90°）から先が部品積み上げ法の値になる。Mach 数は外挿せず、端の値で一定とする。
* **形状**\ ：``panel_mesh`` は回転体と台形フィンに限られる。``stl`` と ``step`` は、フィンの縁の面を ``fin_size`` で解像した場合に限り、縁の圧力抗力が軸力に入る。そろった後縁の底面抗力は、後縁の面の幅がスパン方向に一定であるとして求める。
* **メッシュ**\ ：メッシュ収束は完全でなく、フィンの面を 1 mm より細かくした計算はない。STL のメッシュは作成のたびに少し変わる。
* **ロール減衰**\ ：Euler の解で、フィンの摩擦を含まない。符号とほぼ 0 の検査に通らない Mach 数は部品積み上げ法の値になる。

実装上の制約の一覧は :ref:`sec-lim-cfd` にある。

.. _sec-cfd-trust:

どこまで信頼してよいか
~~~~~~~~~~~~~~~~~~~~~~

CFD が与える値は、法線力 :math:`C_N`、圧力中心 :math:`x_{cp}`、軸力のうち圧力による抗力（RANS では摩擦も）、横滑りを解けば横力 :math:`C_Y` とヨーモーメント :math:`C_n`、``roll_damping`` ならロール減衰 :math:`C_{lp}` である。
それ以外はモデルで補う（:numref:`fig-cfd-supplied`）。検証と実測との比較を、スコープを区別して示す。

検証では、円すいの表面圧力が Taylor–Maccoll の解 :cite:`taylormaccoll` に近づくこと、``alpha_mode = "mirror"`` で :math:`\alpha=0` の見かけの非対称性が消えること、メッシュを細かくすると :math:`C_N` が収束することを確かめた（:ref:`sec-vaero-cfd`）。
RANS は、平板の摩擦が NASA TMR の SA の解や van Driest II と 1.2 % 以内で一致し、サンプル機体の係数はメッシュに対して単調に収束する（:ref:`page-vv-rans-verification`。辺ごとの制限関数と SI 単位での確認で、既定の組み合わせでは確かめていない）。
手法どうしの相互比較では、亜音速の :math:`C_{N\alpha}` は部品積み上げ法よりパネル法と CFD が近く、RANS は Euler の CFD と :math:`C_N` で 3.6〜5.1 % で一致する（:ref:`sec-vaero-compare`）。
実測との比較は、Basic Finner の超音速（Mach 1.08–4.30）の射場試験だけである。Euler の :math:`C_{N\alpha}` は実測より 3〜11 % 小さく、:math:`x_{cp}` は 0.2 口径以内で合う。
既定の設定の RANS の :math:`C_{N\alpha}` は、収束したケースだけから求めた有効な 5 点で 2.9〜7.3 % 小さく（無効な 3 点を含めても 8 つの Mach 数のすべてで小さい）、:math:`x_{cp}` は 1.4 % 以内である。比べる 32 点のうち 13 点は、収束していないケースを含むので無効である（:ref:`page-vv-validation-basic-finner`）。

RANS で確かめていない、または基準を満たさない条件は次のとおりである（検証の項目と結果は :numref:`tbl-rans-gates`）。

* 亜音速の :math:`\alpha=0` の非対称：底面の後ろの剥離した流れの非対称な解で、:math:`M=0.8` の :math:`C_N(0)` が残る。``alpha_mode = "mirror"`` が :math:`\pm\alpha` の組合せで取り除く。
* 迎角 0 の収束：一様流から始めた :math:`\alpha=0` のケースは、残差の下がりが必要な 3 桁に届かず停滞と判定されることがあり、そのときは収束した隣のケースの解から解き直す（:ref:`sec-cfd-int-rans-accept`）。サンプル機体の係数表（既定の設定）では、:math:`M=0.3`、0.8、2 の :math:`\alpha=0` が解き直しで収束し、20 ケースすべてが収束した（:ref:`sec-cfd-rans-table`）。隣のケースは一様流からの解から始めているので、この一致は、解が始め方によらないことまでは示さない。Basic Finner の記録（解き直しのない版で解いた）では、56 ケースのうち 7 ケース（:math:`M=1.832`、2.375、3.734、4.3 の :math:`\alpha=0` と、1.832 の :math:`-1^\circ`、2.375 の :math:`-4^\circ`、3.734 の :math:`+4^\circ`）が停滞した（:ref:`sec-validation-results`）。
* 底面の流れ、壁関数の ``yplus``：確かめていない。CAD のモデルの解は、Basic Finner の実測との比較だけで、検証（基準解やメッシュの収束との比較）はしていない。

検証の全体は :ref:`page-vv-cfd-verification` にある。

関連する設定
------------

迎角と Mach 数の格子は ``machs``、``alphas_deg``、``betas_deg``、``alpha_mode``、``alpha_max_deg``、ロール減衰は ``roll_damping`` で決める。
底面の力を CFD から取るかは ``rans_base``、一般表の Mach 数の刻みは ``general_mach_step`` で決める。
``extrapolation`` は表の格子の外の引き出しだけに効き、CFD の領域の外のつなぎには効かない。
解く条件の設定は :ref:`page-theory-cfd-choose` にある。各キーの型、既定値、値の範囲は :ref:`page-reference-config-cfd` にある。
