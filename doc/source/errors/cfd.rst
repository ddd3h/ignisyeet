.. _errors-cfd:

CFD のエラーとワーニング
========================

CFD（SU2 によるテーブル作成、``cfd-check``）のエラーとワーニングのコードである。コードは ``IY-F`` に 3 桁の番号が続く形で、エラーは 001 から 499、ワーニングは 500 から 999 である。
メッシャーのスクリプトが出すエラーはログの末尾に ``[IY-F0nn] mesh error: ...`` の形で現れ、:ref:`IY-F010` のコードは付かない。
画面には ``error[IY-F118]: aero.cfd: case m0.500_a00.00 failed: …`` や ``warning[IY-F523]: aero.cfd: case m0.500_a00.00: …`` のように、コードの後ろに ``aero.cfd:`` とケース名が続く形で出る。
``cfd_cases.csv`` と ``cfd_report.json`` などの機械出力の文字列には、``[IY-F118] …`` のままコードを先頭に付けて書く。
表を作り終えたときのワーニングには、画面に出ず ``cfd_report.json`` の ``warnings`` にだけ入るものがある。そのコードのページに、そう書いてある。
CFD の設定値の検査で出るコード（``IY-C``）は設定のエラー一覧にある。

.. _IY-F001:

IY-F001
-------

重大度: エラー

メッセージ::

    error[IY-F001]: SU2 is not installed (install with `install.sh --cfd`, see the CFD chapter of the documentation)
      - <tool>: <problem>

意味
    CFD に必要なツール（SU2_CFD、ランク数が 2 以上のときの mpirun、gmsh を含む Python、surface = "stl" のときの manifold3d）のいずれかが見つからないか、動作しない。各行にツール名と原因が並ぶ。

主な原因
    CFD 用環境を導入していない。IGNISYEET_CFD_PREFIX、aero.cfd.prefix、aero.cfd.su2 が実際の場所を指していない。SU2 のバイナリが実行できない。

対処
    ``install.sh --cfd`` で導入するか、``IGNISYEET_CFD_PREFIX`` を導入先に合わせる。``ignisyeet cfd-check`` で各ツールの状態を確認できる。

関連
    :ref:`sec-cfd-native`

.. _IY-F002:

IY-F002
-------

重大度: エラー

メッセージ::

    error[IY-F002]: a single CFD case needs about <x> GB (<Euler|RANS> on <cells> cells / <nodes> nodes, <n> ranks), more than the memory budget of <y> GB (<source>); use a coarser mesh (a larger wall_size), fewer ranks_per_case (about 40 MB each), or raise resources.memory_gb

意味
    メッシュの規模から見積もった 1 ケース分のメモリが、使えるメモリ予算を超えている。1 ケースも実行できないため計算を始めない。メッセージ本文は ``aero.cfd:`` と空白の後ろに表示される。

主な原因
    wall_size が小さすぎる。RANS のメッシュが大きい。ranks_per_case が多い。他のプログラムがメモリを使っていて空きが少ない。

対処
    wall_size を大きくする（RANS では既定値 0.005 m を目安にする）か、ranks_per_case を減らす。メモリを空けられるときは resources.memory_gb を指定する。

関連
    :ref:`[resources] の資源指定 <sec-cfd-resources>`

.. _IY-F003:

IY-F003
-------

重大度: エラー

メッセージ::

    error[IY-F003]: no CFD cases to build a table from

意味
    空気力テーブルを組み立てる CFD ケースが 1 つもない。

主な原因
    aero.cfd のマッハ数または迎角の指定が空になっている。

対処
    aero.cfd.machs と alphas_deg に値を指定する。

関連
    :ref:`sec-cfd-table-build`

.. _IY-F004:

IY-F004
-------

重大度: エラー

メッセージ::

    error[IY-F004]: all CFD cases at the <lowest|highest> Mach number (<M>) failed (or have no angle of attack above 0 | have no usable angles); the table cannot be bridged there

意味
    テーブルの端にあたるマッハ数で、収束したケースが 1 つもない。端の列は内挿で埋められないためテーブルを作れない。

主な原因
    そのマッハ数のケースがすべて発散・未収束・打ち切りになった。有効な迎角が 0 度以下しか残っていない。

対処
    cfd_cases.csv と各ケースの su2.log で失敗理由（F110 から F123）を確認し、メッシュや反復数を見直す。端のマッハ数を計算範囲から外す方法もある。

関連
    :ref:`sec-cfd-table-build`

.. _IY-F005:

IY-F005
-------

重大度: エラー

メッセージ::

    error[IY-F005]: surface = "stl" needs the STL triangles

意味
    surface = "stl" の CFD に STL の三角形が渡されていない。

主な原因
    形状が STL ではなくパラメータ記述から作られている。

対処
    geometry.source を STL にするか、surface を panel_mesh にする。

関連
    :ref:`sec-cfd-stl`

.. _IY-F006:

IY-F006
-------

重大度: エラー

メッセージ::

    error[IY-F006]: surface = "step" needs the STL triangles (the registration reference)

意味
    surface = "step" では、STEP との位置合わせの基準になる STL が必要である。

主な原因
    形状が STL から読み込まれていない。

対処
    STL から形状を読み込む設定にする。

関連
    :ref:`sec-cfd-step`

.. _IY-F007:

IY-F007
-------

重大度: エラー

メッセージ::

    error[IY-F007]: the python module manifold3d is missing (needed for surface = "stl"); install it with: <python> -m pip install manifold3d

意味
    surface = "stl" の部品の和集合に使う manifold3d が、gmsh を含む Python にない。

主な原因
    manifold3d を導入していない環境である。

対処
    表示された ``pip install`` を実行するか、``install.sh --cfd`` を再実行する。

関連
    :ref:`sec-cfd-stl`、:ref:`sec-cfd-native`

.. _IY-F010:

IY-F010
-------

重大度: エラー

メッセージ::

    error[IY-F010]: [RANS mesh of M = <Mach>: ]<what> failed (log: <path>):
    <last lines of the log>

意味
    メッシャー（gmsh を呼ぶ Python）が異常終了した。スクリプト自身のコード付きエラーがログの末尾にあるときは、このコードは付かずそちらのコードだけが表示される。
    RANS は Mach 数ごとにメッシュを作るので、どの Mach 数のメッシュで起きたかが ``RANS mesh of M = <Mach>:`` で示される（:ref:`IY-F011 <IY-F011>` と :ref:`IY-F012 <IY-F012>` も同じ）。

主な原因
    gmsh の内部エラー。入力形状またはメッシュ設定が gmsh の扱える範囲を超えた。

対処
    ログの末尾を読み、wall_size や形状を見直す。表示された log のパスに全文がある。

関連
    :ref:`sec-cfd-stl`、:ref:`sec-cfd-step`

.. _IY-F011:

IY-F011
-------

重大度: エラー

メッセージ::

    error[IY-F011]: [RANS mesh of M = <Mach>: ]<what> failed (killed by signal <n>[ (most likely out of memory: close other programs or use a larger wall_size)]) (log: <path>):
    <last lines of the log>

意味
    メッシャーがシグナルで強制終了された。シグナル 9（SIGKILL）は多くの場合メモリ不足による強制終了である。

主な原因
    メモリ不足。メッシュが細かすぎる。

対処
    他のプログラムを閉じるか、wall_size を大きくする。

関連
    :ref:`[resources] の資源指定 <sec-cfd-resources>`

.. _IY-F012:

IY-F012
-------

重大度: エラー

メッセージ::

    error[IY-F012]: [RANS mesh of M = <Mach>: ]aero.cfd: the RANS boundary-layer mesh needs a fin layout symmetric about the y = 0 plane (fin_roll_deg = <deg> with <n> fins is not): use a symmetric fin_roll_deg (for example 0 or 45 with 4 fins) or model = "euler"

意味
    RANS の境界層メッシュは半断面で作るため、フィン配置が y = 0 面について対称である必要がある。

主な原因
    fin_roll_deg がフィン配置を y = 0 に対して非対称にしている。

対処
    対称になる fin_roll_deg にするか、model = "euler" にする。

関連
    :ref:`sec-cfd-prism`、:ref:`sec-cfd-domain`

.. _IY-F020:

IY-F020
-------

重大度: エラー

メッセージ::

    error[IY-F020]: mesh error: the prismatic boundary layer needs the half model (a fin layout symmetric about y = 0) without z_mirror

意味
    プリズム境界層は半断面モデルでのみ作れる。

主な原因
    全域メッシュまたは z_mirror のメッシュが指定されている。

対処
    対称なフィン配置の半断面メッシュにするか、model = "euler" にする。

関連
    :ref:`sec-cfd-prism`

.. _IY-F021:

IY-F021
-------

重大度: エラー

メッセージ::

    error[IY-F021]: mesh error: boolean operations produced <n> volumes (expected 1); the geometry may be invalid

意味
    計算領域を作るブーリアン演算の結果が、1 つの体積にならなかった。

主な原因
    形状が閉じていない。部品が離れている、または重なりが不正である。CAD の形状で半領域を切り出すときは、演算そのものが失敗することもあり、そのときは自動で全領域をメッシュにやり直す。

対処
    形状を修正して閉じた 1 つの立体にする。

関連
    :ref:`sec-cfd-domain`

.. _IY-F022:

IY-F022
-------

重大度: エラー

メッセージ::

    error[IY-F022]: mesh error: could not classify the boundary faces[ (wall <n>, base <n>, cut <n>): the shape needs aft-facing faces at its base x = <x> m | facets]

意味
    境界面を壁・底面・対称面などに分類できなかった。

主な原因
    底面が x = 機体長さ の平面になっていない。形状の座標系が想定とずれている。CAD の形状では、半領域を切り出すブーリアン演算が失敗して壁面が残らなかったことも原因になる。

対処
    機体が x = 機体長さの平らな底面で終わる形状にする。CAD の形状で半領域が切り出せないときは、自動で全領域をメッシュにやり直す。全領域でもこのエラーが出るときは、形状に原因がある。

関連
    :ref:`sec-cfd-stl-base`

.. _IY-F023:

IY-F023
-------

重大度: エラー

メッセージ::

    error[IY-F023]: mesh error: the volume mesh is empty (3D meshing failed)

意味
    体積メッシュに要素が 1 つもできなかった。

主な原因
    表面メッシュが不正で gmsh が体積を作れなかった。

対処
    wall_size を変えるか、形状を修正する。

関連
    :ref:`sec-cfd-domain`

.. _IY-F024:

IY-F024
-------

重大度: エラー

メッセージ::

    error[IY-F024]: mesh error: 3D meshing failed (algorithm <n>): <gmsh message>

意味
    gmsh の 3 次元メッシングが失敗した。HXT で失敗した Euler メッシュは Delaunay で 1 度やり直す。

主な原因
    品質の悪い表面メッシュ。鋭い先端や極端に小さな面。

対処
    stl_remesh = "none" や wall_size を試す。

関連
    :ref:`sec-cfd-stl`、:ref:`sec-cfd-step`

.. _IY-F030:

IY-F030
-------

重大度: エラー

メッセージ::

    error[IY-F030]: mesh error: the wall surface mesh is not manifold (<n> edges with more than two triangles)

意味
    境界層を作る壁の表面メッシュに、3 枚以上の三角形が共有する辺がある。

主な原因
    壁が自己交差している。

対処
    形状を修正する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F031:

IY-F031
-------

重大度: エラー

メッセージ::

    error[IY-F031]: mesh error: the wall surface mesh is not orientable

意味
    壁の表面メッシュの向きを揃えられない。

主な原因
    メビウスの帯のような不正な接続がある。

対処
    形状を修正する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F032:

IY-F032
-------

重大度: エラー

メッセージ::

    error[IY-F032]: mesh error: the wall surface mesh has non-triangular elements

意味
    壁の表面メッシュに三角形以外の要素がある。

主な原因
    gmsh が四角形などを出力した。

対処
    wall_size を変えて再実行する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F033:

IY-F033
-------

重大度: エラー

メッセージ::

    error[IY-F033]: mesh error: the wall has <n> open edges (the shape is not closed)

意味
    壁面に開いた辺があり、閉じた立体になっていない。

主な原因
    形状に穴や隙間がある。

対処
    形状を閉じた立体に修正する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F034:

IY-F034
-------

重大度: エラー

メッセージ::

    error[IY-F034]: mesh error: the wall has an open edge away from the symmetry plane

意味
    対称面以外の場所に開いた辺がある。

主な原因
    半断面に切った壁面が対称面以外で開いている。

対処
    形状を修正するか shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-prism`、:ref:`sec-cfd-stl-symmetry`

.. _IY-F035:

IY-F035
-------

重大度: エラー

メッセージ::

    error[IY-F035]: mesh error: unexpected element type <n> on the outer surfaces | outside the boundary layer

意味
    境界層メッシュの処理が想定外の要素種別に出会った。

主な原因
    gmsh の出力が想定と違う（内部エラー）。

対処
    ログを添えて報告する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F036:

IY-F036
-------

重大度: エラー

メッセージ::

    error[IY-F036]: mesh error: the tetrahedral mesh outside the boundary layer failed (<gmsh message>)<hint>

意味
    境界層の外側の四面体メッシュが作れなかった。

主な原因
    境界層の上面が品質の悪い表面になっている。

対処
    wall_size や yplus を見直す。

関連
    :ref:`sec-cfd-prism`

.. _IY-F037:

IY-F037
-------

重大度: エラー

メッセージ::

    error[IY-F037]: mesh error: a tetrahedron uses an unknown node

意味
    生成したメッシュに、存在しない節点を指す要素がある。

主な原因
    ソフトウェアの誤り。

対処
    ログと設定ファイルを添えて報告する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F038:

IY-F038
-------

重大度: エラー

メッセージ::

    error[IY-F038]: mesh error: the prismatic boundary layer is invalid: <inverted prisms, non-positive cells, ...><hint>

意味
    プリズム境界層に反転した要素などが残った。平滑化を強めた再試行（BL_ATTEMPTS）でも直らなかった場合に出る。

主な原因
    層が厚すぎる。凹角や薄いフィンで法線が交差している。

対処
    yplus を上げる、wall_size を大きくする、形状の鋭い凹角を緩める。

関連
    :ref:`sec-cfd-prism`

.. _IY-F039:

IY-F039
-------

重大度: エラー

メッセージ::

    error[IY-F039]: mesh error: the volume mesh is invalid: <n> cells of non-positive volume, <n> boundary faces without marker, <n> marker faces inside

意味
    書き出す前の体積メッシュの検査で不正が見つかった。

主な原因
    gmsh が不正な要素を出した。

対処
    wall_size を変えて再実行する。

関連
    :ref:`sec-cfd-step`

.. _IY-F040:

IY-F040
-------

重大度: エラー

メッセージ::

    error[IY-F040]: mesh error: <file> contains no closed solid (<n> faces could not be sewn into one); export the rocket as a solid body

意味
    CAD ファイルに閉じたソリッドがない。

主な原因
    サーフェスだけで書き出している。面が縫い合わされていない。

対処
    CAD でソリッド体として書き出し直す。

関連
    :ref:`sec-cfd-step`

.. _IY-F041:

IY-F041
-------

重大度: エラー

メッセージ::

    error[IY-F041]: mesh error: gmsh cannot mesh the surface of <file>, even after shape healing (<detail>); repair the CAD model or export it again

意味
    形状修復の後でも CAD 面の表面メッシュを作れない。

主な原因
    CAD モデルの面が壊れている。

対処
    CAD モデルを修復するか書き出し直す。

関連
    :ref:`sec-cfd-step`

.. _IY-F042:

IY-F042
-------

重大度: エラー

メッセージ::

    error[IY-F042]: mesh error: unknown mode <mode>

意味
    メッシュ生成が未対応の動作モードを受け取った。

主な原因
    ソフトウェアの誤り。

対処
    ログと設定ファイルを添えて報告する。

.. _IY-F043:

IY-F043
-------

重大度: エラー

メッセージ::

    error[IY-F043]: mesh error: the prepared shape has no solid

意味
    準備した形状にソリッドが残っていない。

主な原因
    CAD の読み込み・融合で形状が消えた。

対処
    CAD ファイルの内容を確認する。

関連
    :ref:`sec-cfd-step`

.. _IY-F044:

IY-F044
-------

重大度: エラー

メッセージ::

    error[IY-F044]: mesh error: the surface mesh of the CAD faces <faces> has duplicated or degenerate triangles with every surface algorithm

意味
    どの表面アルゴリズムでも、示した CAD 面のメッシュに重複または退化した三角形が残る。

主な原因
    CAD 面の形状が壊れている。

対処
    該当する面を CAD で修復する。

関連
    :ref:`sec-cfd-step`

.. _IY-F045:

IY-F045
-------

重大度: エラー

メッセージ::

    error[IY-F045]: mesh error: the prismatic boundary layer is not built on the quarter domain

意味
    プリズム境界層は 1/4 領域では作れない。

主な原因
    RANS で 1/4 領域のメッシュが選ばれた。通常は選ばれない組み合わせで、ソフトウェアの誤りである。

対処
    ログと設定ファイルを添えて報告する。

関連
    :ref:`sec-cfd-prism`

.. _IY-F046:

IY-F046
-------

重大度: エラー

メッセージ::

    error[IY-F046]: mesh error: the quarter domain cannot be cut from the shape (no wall faces left); QUARTER_FAILED

意味
    形状から 1/4 領域を切り出せない。通常は半断面メッシュに切り替えて続行する。

主な原因
    OpenCASCADE のブーリアン演算が失敗した。

対処
    自動で半断面にやり直す。繰り返す場合は shape_symmetry を見直す。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F047:

IY-F047
-------

重大度: エラー

メッセージ::

    error[IY-F047]: mesh error: no base faces (aft-facing faces at the base x = <x> m) found; the shape must end in a flat base or use base_treatment = "fairing"

意味
    底面（x = 機体長さ にある後ろ向きの面）が見つからない。

主な原因
    形状が平らな底面で終わっていない。

対処
    平らな底面で終わる形状にするか base_treatment = "fairing" を使う。

関連
    :ref:`sec-cfd-stl-base`

.. _IY-F050:

IY-F050
-------

重大度: エラー

メッセージ::

    error[IY-F050]: mesh error: stl_remesh must be classify or none, got <value>

意味
    ``aero.cfd.stl_remesh`` の値が不正である。

主な原因
    値が ``"classify"`` でも ``"none"`` でもない。

対処
    ``aero.cfd.stl_remesh`` を ``"classify"`` か ``"none"`` にする。

関連
    :ref:`sec-cfd-stl`

.. _IY-F051:

IY-F051
-------

重大度: エラー

メッセージ::

    error[IY-F051]: mesh error: gmsh cannot parametrise the united surface (<detail>). Sharp apexes and facets of very poor quality do that; stl_remesh = "none" meshes the triangles as they are (the fins are then under-resolved).

意味
    gmsh が和集合の表面を再パラメータ化できない。

主な原因
    鋭い頂点や品質の極端に悪い三角形がある。

対処
    stl_remesh = "none" にする。フィンの分解能は下がる。

関連
    :ref:`sec-cfd-stl`、:ref:`sec-cfd-fidelity`

.. _IY-F052:

IY-F052
-------

重大度: エラー

メッセージ::

    error[IY-F052]: mesh error: the STL surface has no triangles

意味
    STL の表面に三角形がない。

主な原因
    STL が空、または前処理で全部除かれた。

対処
    STL を確認する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F053:

IY-F053
-------

重大度: エラー

メッセージ::

    error[IY-F053]: mesh error: a boundary curve of the clipped surface (bounding box <bb>) lies in neither or both symmetry planes

意味
    対称面で切った表面の境界曲線が、どちらの対称面にも属さないか、両方に属している。

主な原因
    形状が対称面できれいに切れていない。

対処
    shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F054:

IY-F054
-------

重大度: エラー

メッセージ::

    error[IY-F054]: mesh error: the cut of the clipped surface is not a closed curve

意味
    対称面での切り口が閉曲線になっていない。

主な原因
    形状が対称面できれいに切れていない。

対処
    shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F055:

IY-F055
-------

重大度: エラー

メッセージ::

    error[IY-F055]: mesh error: the cut of the clipped surface is not one open curve between two points on the axis (end points <points>)

意味
    切り口が、軸上の 2 点を結ぶ 1 本の開曲線になっていない。

主な原因
    形状が軸対称・面対称から外れている。

対処
    shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F056:

IY-F056
-------

重大度: エラー

メッセージ::

    error[IY-F056]: mesh error: broken cut curve

意味
    切り口の曲線が途切れている。

主な原因
    形状が対称面できれいに切れていない。

対処
    shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F057:

IY-F057
-------

重大度: エラー

メッセージ::

    error[IY-F057]: mesh error: unexpected cut curves of the clipped surface (y = 0: <n>, z = 0: <n>)

意味
    切り口の曲線の本数が想定と違う。

主な原因
    形状が対称面できれいに切れていない。

対処
    shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F058:

IY-F058
-------

重大度: エラー

メッセージ::

    error[IY-F058]: mesh error: the cuts at y = 0 and z = 0 do not meet at the same points of the axis

意味
    y = 0 と z = 0 の切り口が軸上の同じ点で交わらない。

主な原因
    形状が軸対称から外れている。

対処
    shape_symmetry = "none" か "pitch_plane" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F059:

IY-F059
-------

重大度: エラー

メッセージ::

    error[IY-F059]: mesh error: no base facets (aft-facing facets at x = length) found; the STL must end in a flat base or use base_treatment = fairing

意味
    STL に底面の三角形が見つからない。

主な原因
    STL が平らな底面で終わっていない。

対処
    平らな底面で終わる STL にするか base_treatment = "fairing" を使う。

関連
    :ref:`sec-cfd-stl-base`

.. _IY-F060:

IY-F060
-------

重大度: エラー

メッセージ::

    error[IY-F060]: union error: component <i> (<file>) is not a valid manifold: <status>

意味
    和集合を取る前の検査で、STL の部品が有効な多様体ではない。

主な原因
    STL の部品に穴や自己交差がある。

対処
    STL を修復する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F061:

IY-F061
-------

重大度: エラー

メッセージ::

    error[IY-F061]: union error: component <i> has a non-positive volume <v> (inside-out?)

意味
    STL の部品の体積が 0 以下である。

主な原因
    面の向きが反転している。

対処
    STL の法線の向きを直す。

関連
    :ref:`sec-cfd-stl`

.. _IY-F062:

IY-F062
-------

重大度: エラー

メッセージ::

    error[IY-F062]: union error: manifold3d returned <status>

意味
    manifold3d の和集合演算がエラーを返した。

主な原因
    部品同士の接触が不正である。

対処
    STL を修復する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F063:

IY-F063
-------

重大度: エラー

メッセージ::

    error[IY-F063]: union error: the united solid has a non-positive volume <v>

意味
    和集合の体積が 0 以下である。

主な原因
    部品の向きが不整合である。

対処
    STL を修復する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F064:

IY-F064
-------

重大度: エラー

メッセージ::

    error[IY-F064]: union error: the united surface consists of several detached bodies (genus <g>): a part of the STL (e.g. a fin) does not touch the rest

意味
    和集合が互いに離れた複数の物体になっている。

主な原因
    フィンなどの部品が本体に接していない。

対処
    部品が本体に接する（食い込む）よう STL を直す。

関連
    :ref:`sec-cfd-stl`

.. _IY-F070:

IY-F070
-------

重大度: エラー

メッセージ::

    error[IY-F070]: aero.cfd.step_unit = "<unit>": the length unit of <file> cannot be read from the file, so it cannot be overridden; use step_unit = "auto"

意味
    ファイルから長さの単位を読めないため step_unit で上書きできない。

主な原因
    単位を持たない形式（IGES など）で step_unit を指定した。

対処
    step_unit = "auto" にする。

関連
    :ref:`sec-cfd-step`

.. _IY-F071:

IY-F071
-------

重大度: エラー

メッセージ::

    error[IY-F071]: aero.cfd.surface = "step": <file> does not describe the same rocket as rocket.stl (compared in the CFD frame, after the transform of the STL):
      - <problem>
      <registration summary>
      likely cause: <cause>

意味
    STEP と STL の位置合わせ検査で、2 つが同じ機体でないと判定された。
    検査は、CFD の座標で STL と CAD を比べ、次の条件をすべて満たすときに同じ機体とみなす。
    :math:`L` は STL から抽出した全長、:math:`h_w` は ``wall_size`` である。

    * STL の包含箱が、CAD の包含箱に :math:`0.01L` の余裕で収まる。
    * ノーズの先端（:math:`x` の最小値）の差が :math:`0.01L` 以下である。
    * CAD の包含箱が、どの軸でも STL の 1.25 倍を超えない。
    * STL の面上の点が、ほぼすべて CAD の面から :math:`\max(2h_w,\,0.01L)` 以内にある。CAD の立体の内側に深く埋まった STL の面（胴体に差し込んだ箱で表したフィンなど）は除く。

    STL の面から :math:`\max(h_w,\,0.002L)` より離れた CAD だけの部分は、細部として許される。
    サンプル機体（:math:`L` = 1.5 m）を ``wall_size`` 2 mm で比べると、許容は 15 mm である。

主な原因
    リビジョンの違う CAD モデル。単位の取り違え。座標系のずれ。

対処
    表示された原因を確認し、STEP と STL を同じモデルから書き出す。

関連
    :ref:`読み込みと位置合わせの報告 <sec-cfd-step-report>`

.. _IY-F072:

IY-F072
-------

重大度: エラー

メッセージ::

    error[IY-F072]: aero.cfd.step_file <file>: not a STEP, IGES or BREP file

意味
    ファイルの形式が STEP・IGES・BREP のどれでもない。

主な原因
    拡張子や内容が違う。

対処
    STEP、IGES、BREP のファイルを指定する。

関連
    :ref:`sec-cfd-step`

.. _IY-F073:

IY-F073
-------

重大度: エラー

メッセージ::

    error[IY-F073]: cannot read the CAD file aero.cfd.step_file = <file>

意味
    CAD ファイルを読み込めない。

主な原因
    パスの誤り。読み取り権限がない。

対処
    step_file のパスと権限を確認する。

関連
    :ref:`sec-cfd-step`

.. _IY-F074:

IY-F074
-------

重大度: エラー

メッセージ::

    error[IY-F074]: aero.cfd.surface = "step": <fairing error>

意味
    base_treatment = "fairing" の円錐を CAD 形状に融合できなかった。

主な原因
    底面付近の CAD 形状が融合に適さない。

対処
    base_treatment = "flat" にするか、底面付近の形状を見直す。

関連
    :ref:`sec-cfd-stl-base`

.. _IY-F075:

IY-F075
-------

重大度: エラー

メッセージ::

    error[IY-F075]: aero.cfd.surface = "step": the shape has no base faces (aft-facing faces at the base x = <x> m of the STL geometry); the CAD model must end in a flat base

意味
    CAD 形状に底面がない。

主な原因
    CAD モデルが平らな底面で終わっていない。

対処
    平らな底面で終わるモデルにする。

関連
    :ref:`sec-cfd-step`

.. _IY-F076:

IY-F076
-------

重大度: エラー

メッセージ::

    error[IY-F076]: shape_symmetry = "axisymmetric" needs a surface that is mirror symmetric about y = 0 and z = 0, but the united STL is not:
      <y = 0 check>
      <z = 0 check>
      use shape_symmetry = "auto" (the planes that pass the check are used) or "none" (full domain)

意味
    shape_symmetry = "axisymmetric" が指定されているが、表面が両方の面について対称ではない（STEP では "the CAD shape is not" と表示される）。

主な原因
    形状が実際に非対称。許容差が小さすぎる。

対処
    shape_symmetry = "auto" か "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F077:

IY-F077
-------

重大度: エラー

メッセージ::

    error[IY-F077]: shape_symmetry = "pitch_plane" needs a surface that is mirror symmetric about y = 0, but the united STL is not:
      <y = 0 check>
      use shape_symmetry = "auto" or "none" (full domain)

意味
    shape_symmetry = "pitch_plane" が指定されているが、表面が y = 0 について対称ではない。

主な原因
    形状が実際に非対称。

対処
    shape_symmetry = "auto" か "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F078:

IY-F078
-------

重大度: エラー

メッセージ::

    error[IY-F078]: the mesh <file> has no wall facets

意味
    メッシュに壁面の要素がない。

主な原因
    メッシュの境界名が想定と違う。

対処
    メッシュを作り直す（work ディレクトリの mesh を消す）。

関連
    :ref:`sec-cfd-fidelity`

.. _IY-F080:

IY-F080
-------

重大度: エラー

メッセージ::

    error[IY-F080]: the wall surface is not watertight: <n> edges belong to only one triangle (holes) and <n> edges to more than two (non-manifold); CFD needs a closed surface

意味
    壁面が閉じていない。STL では先頭に ``STL component <i> (...)`` の説明が付く。

主な原因
    穴や非多様体の辺がある。

対処
    形状を閉じた表面に修復する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F081:

IY-F081
-------

重大度: エラー

メッセージ::

    error[IY-F081]: the STL has no usable triangles

意味
    STL に使える三角形がない。

主な原因
    STL が空、または退化した三角形だけである。

対処
    STL を確認する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F082:

IY-F082
-------

重大度: エラー

メッセージ::

    error[IY-F082]: STL component <i> is not a manifold surface: the edge (<a>, <b>) belongs to <n> facets

意味
    STL の部品に 3 枚以上の面が共有する辺がある。

主な原因
    自己交差や重複した面がある。

対処
    STL を修復する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F083:

IY-F083
-------

重大度: エラー

メッセージ::

    error[IY-F083]: clipping at the symmetry plane left <n> open edges off the plane and <m> non-manifold edges

意味
    対称面で切った表面が閉じない。先頭に "the united STL surface cannot be clipped at the symmetry plane; use shape_symmetry = \"none\"" が付く。

主な原因
    形状が対称面できれいに切れていない。

対処
    shape_symmetry = "none" にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F084:

IY-F084
-------

重大度: エラー

メッセージ::

    error[IY-F084]: STL component <i> (<n> triangles) encloses no volume (<v> m^3)

意味
    STL の部品が体積を囲んでいない。

主な原因
    部品が平らである、または退化している。

対処
    STL を修復する。

関連
    :ref:`sec-cfd-stl`

.. _IY-F086:

IY-F086
-------

重大度: エラー

メッセージ::

    error[IY-F086]: half model: clipping at y = 0 left <n> open edges off the symmetry plane and <m> non-manifold edges; use symmetry = false

意味
    半断面モデルの切断で表面が閉じない。

主な原因
    形状が y = 0 についてきれいに切れていない。

対処
    symmetry = false にする。

関連
    :ref:`sec-cfd-stl-symmetry`

.. _IY-F087:

IY-F087
-------

重大度: エラー

メッセージ::

    error[IY-F087]: surface = "step": the wall is the CAD B-rep, which only the mesher tessellates (see step_mesh)

意味
    ``surface = "step"`` の壁面は、CAD の曲面のままメッシュにするので、三角形の形では取り出せない。

主な原因
    ソフトウェアの誤り。

対処
    ログと設定ファイルを添えて報告する。

関連
    :ref:`sec-cfd-step`

.. _IY-F088:

IY-F088
-------

重大度: エラー

メッセージ::

    error[IY-F088]: STL geometry error <e> m (CFD wall vs union <u> m, wall vs input STL <i> m) exceeds max_geometry_error <m> m; use stl_remesh = "none", a smaller wall_size, or raise max_geometry_error

意味
    CFD 壁面と入力 STL の形状誤差が max_geometry_error を超えた。

主な原因
    wall_size に対して形状が細かすぎる。再メッシュで形が崩れた。

対処
    stl_remesh = "none"、wall_size を小さく、または max_geometry_error を大きくする。

関連
    :ref:`sec-cfd-fidelity`、:ref:`sec-cfd-int-fidelity`

.. _IY-F100:

IY-F100
-------

重大度: エラー

メッセージ::

    error[IY-F100]: empty history file

意味
    SU2 の history.csv が空である。

主な原因
    SU2 が反復を出す前に終了した。

対処
    su2.log を確認する。

関連
    :ref:`sec-cfd-run`

.. _IY-F101:

IY-F101
-------

重大度: エラー

メッセージ::

    error[IY-F101]: history header has no columns

意味
    history.csv の見出し行に列がない。

主な原因
    SU2 の出力が壊れている。

対処
    su2.log を確認し、ケースを消して再実行する。

関連
    :ref:`sec-cfd-run`

.. _IY-F102:

IY-F102
-------

重大度: エラー

メッセージ::

    error[IY-F102]: cannot read <file>: <os error>

意味
    history.csv を読めない。

主な原因
    ファイルがない、権限がない。

対処
    work ディレクトリを確認する。

関連
    :ref:`sec-cfd-run`

.. _IY-F103:

IY-F103
-------

重大度: エラー

メッセージ::

    error[IY-F103]: history has neither CFx nor CD and CL | CFz nor CD and CL

意味
    履歴に力係数の列がない。

主な原因
    SU2 の出力列の設定が想定と違う。

対処
    ログを添えて報告する。

関連
    :ref:`sec-cfd-post`

.. _IY-F104:

IY-F104
-------

重大度: エラー

メッセージ::

    error[IY-F104]: history has no CMy | <column>

意味
    履歴にモーメント係数などの必要な列がない。

主な原因
    SU2 の出力列の設定が想定と違う。

対処
    ログを添えて報告する。

関連
    :ref:`sec-cfd-post`

.. _IY-F105:

IY-F105
-------

重大度: エラー

メッセージ::

    error[IY-F105]: non-finite coefficients in the history (diverged case)

意味
    履歴の係数が有限でない。

主な原因
    ケースが発散した。

対処
    メッシュ・マッハ数・CFL を見直す。

関連
    :ref:`sec-cfd-int-convergence`

.. _IY-F110:

IY-F110
-------

重大度: エラー

メッセージ::

    error[IY-F110]: cannot start SU2: <os error>

意味
    SU2 を起動できない。

主な原因
    実行ファイルまたは mpirun が実行できない。

対処
    ``ignisyeet cfd-check`` で確認する。

関連
    :ref:`sec-cfd-native`

.. _IY-F111:

IY-F111
-------

重大度: エラー

メッセージ::

    error[IY-F111]: interrupted

意味
    利用者の中断（Ctrl-C など）で CFD の実行を止めた。

主な原因
    利用者の操作。

対処
    同じ設定で ``ignisyeet aero`` を再実行すると、終わったケース（収束したケースも、``stalled`` などの分類つきで受け入れたケースも）は再利用され、残りのケースだけが解かれる。``aero --force`` で表を作り直している途中で止めたときは、もう一度 ``--force`` を付ける（:ref:`sec-cfd-resume`）。

関連
    :ref:`sec-cfd-run`

.. _IY-F112:

IY-F112
-------

重大度: エラー

メッセージ::

    error[IY-F112]: the history has no CFx, CFy, CFz, CMx, CMy, CMz columns (needed for sideslip, roll and general tables)

意味
    横滑り・ロール・一般形式のテーブルに必要な 6 分力の列が履歴にない。

主な原因
    SU2 の出力列が想定と違う。

対処
    ログを添えて報告する。

関連
    :ref:`sec-cfd-body6`

.. _IY-F113:

IY-F113
-------

重大度: エラー

メッセージ::

    error[IY-F113]: SU2 produced no history.csv; end of su2.log:
    <last lines>

意味
    SU2 が history.csv を出さずに終わった。

主な原因
    設定ファイルかメッシュの読み込みに失敗した。

対処
    su2.log の末尾を読む。

関連
    :ref:`sec-cfd-run`

.. _IY-F114:

IY-F114
-------

重大度: エラー

メッセージ::

    error[IY-F114]: the first-order startup diverged twice (the second time with conservative settings): <reason>

意味
    RANS の 1 次精度の立ち上げが、保守的な設定でやり直しても発散した。

主な原因
    メッシュ品質が悪い。条件が厳しい。

対処
    メッシュ（wall_size, yplus）を見直し、CFL を下げる。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F115:

IY-F115
-------

重大度: エラー

メッセージ::

    error[IY-F115]: the first-order startup produced no density and SA residuals; end of su2_startup.log:
    <last lines>

意味
    立ち上げの履歴に密度と SA の残差がない。

主な原因
    SU2 が早期に終了した。

対処
    su2_startup.log を読む。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F116:

IY-F116
-------

重大度: エラー

メッセージ::

    error[IY-F116]: the first-order startup wrote no <restart file>

意味
    立ち上げがリスタートファイルを書かなかった。

主な原因
    SU2 が書き出す前に終了した。

対処
    su2_startup.log を読む。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F117:

IY-F117
-------

重大度: エラー

メッセージ::

    error[IY-F117]: the second-order stage diverged with the conservative settings of the repeated first-order startup: <reason>

意味
    2 次精度の段が、保守的に繰り返した立ち上げの後でも発散した。

主な原因
    メッシュ品質が悪い。

対処
    メッシュを見直す。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F118:

IY-F118
-------

重大度: エラー

メッセージ::

    error[IY-F118]: diverged twice (the second time with conservative settings): <reason>

意味
    ケースが保守的な設定でやり直しても発散した。

主な原因
    メッシュ品質が悪い。

対処
    メッシュを見直し、CFL を下げる。

関連
    :ref:`sec-cfd-int-convergence`、:ref:`sec-cfd-int-rans-stages`

.. _IY-F119:

IY-F119
-------

重大度: エラー

メッセージ::

    error[IY-F119]: not converged (<timeout|iteration limit|SU2 convergence stop>): classified <diverged|unknown>: <reason>
    error[IY-F119]: not converged (<timeout|iteration limit|SU2 convergence stop>): <reason of the verdict>; classified <diverged|unknown>: <reason>
    error[IY-F119]: not converged (timeout during the first-order startup)

意味
    上の 2 行は Euler と RANS のケースで、履歴が発散と分類された（残差や係数が有限でない、残差が上がり戻った、力が桁違いに大きい）か、判断できなかった（履歴が短すぎる）。RANS では、収束、停滞、振動のどの判定で終わったケースも、分類が発散か判断不能ならこのエラーになり、RANS の判定の理由が前に付く（停滞の判定は、分類が発散か判断不能の間は計算を止めないので、このエラーは反復の上限、時間の上限、または SU2 自身の停止で出る）。暖機起動のケースは、判定にかかわらず（時間の上限で終わったときを除き）、一様流から解き直してからこの判断を受ける。係数が使えないので、ケースは失敗扱いで、テーブルの穴は周囲から補われる。補われた値に依存するノードは、このケースの分類を状態として持つ（:ref:`sec-aero-quality`）。残差が下がりきらないだけのケースは、失敗にならず、分類（``unfinished`` など）を持って受け入れられる（:ref:`IY-F529 <IY-F529>`）。3 行目は、RANS の第 1 段（一次精度の起動）が時間の上限に達したケースである。

主な原因
    解が発散した。履歴が 20 行に満たない。RANS の第 1 段が ``timeout_minutes`` に達した。

対処
    メッシュを見直し、``cfl`` を下げる。短い ``iterations`` で試しているときは、20 以上にする。

関連
    :ref:`sec-cfd-int-convergence`、:ref:`sec-cfd-int-rans-accept`

.. _IY-F120:

IY-F120
-------

重大度: エラー

メッセージ::

    error[IY-F120]: <SU2> was killed by signal 9 (SIGKILL; most likely out of memory: about <x> GB per case with <n> ranks and <m> concurrent cases; lower parallel_cases or ranks_per_case); end of <log>:
    <last lines>

意味
    SU2 が SIGKILL で終了した。多くはメモリ不足である。

主な原因
    同時実行数に対してメモリが足りない。

対処
    parallel_cases または ranks_per_case を減らす。

関連
    :ref:`[resources] の資源指定 <sec-cfd-resources>`

.. _IY-F121:

IY-F121
-------

重大度: エラー

メッセージ::

    error[IY-F121]: <SU2> was killed by signal <n>; end of <log>:
    <last lines>

意味
    SU2 がシグナルで終了した。

主な原因
    外部から止められた、または異常終了した。

対処
    ログの末尾を読む。

関連
    :ref:`sec-cfd-run`

.. _IY-F122:

IY-F122
-------

重大度: エラー

メッセージ::

    error[IY-F122]: <SU2> exited with <status>; end of <log>:
    <last lines>

意味
    SU2 が異常終了コードで終了した。

主な原因
    設定の誤り、メッシュの不具合、発散。

対処
    ログの末尾を読む。

関連
    :ref:`sec-cfd-run`

.. _IY-F123:

IY-F123
-------

重大度: エラー

メッセージ::

    error[IY-F123]: the CFD mode needs a Unix-like system (Linux, macOS or WSL)

意味
    CFD は Unix 系 OS でのみ動く。

主な原因
    Windows のネイティブ環境で実行した。

対処
    Linux、macOS、WSL で実行する。

関連
    :ref:`sec-cfd-native`

.. _IY-F124:

IY-F124
-------

重大度: エラー

メッセージ::

    error[IY-F124]: <restart.dat|restart_startup.dat> is incomplete: <reason>; SU2 was stopped while it was writing the file, or the disk is full. The case is solved again when the table is built again (`ignisyeet aero --force` if the run wrote a table)
    error[IY-F124]: <restart.dat|restart_startup.dat> is missing: SU2 writes it when it finishes; SU2 was stopped while it was writing the file, or the disk is full. The case is solved again when the table is built again (`ignisyeet aero --force` if the run wrote a table)

意味
    ケースの最後に SU2 が残したリスタートファイル（``restart.dat``、RANS の初期段階では ``restart_startup.dat``）が途中で切れている。ファイルは、変数の数と点の数が先頭に書かれ、それから決まる大きさと一致しなければならない。2 行目は、終わるよう頼んだ（または止めた）SU2 が、最後の書き込みでこのファイルを残さなかったときである。切れたファイルも欠けたファイルも、次のケースの初期値にも、再開にも使わない。ケースは失敗扱いで、結果の表は周囲のケースで補われる。大きさの確認は、書き込みの途中で止められたファイルが、大きさだけ満たして中に書かれなかった部分を持つ場合は見つけられない（SU2 は各プロセスが自分の位置に書く）。そのため SU2 は、書き込みの途中で止めずに、終わるのを待つ。

主な原因
    SU2 が書き込みの途中で止められた。ディスクの空きがなくなった。

対処
    ディスクの空きを確かめて再実行する。表ができていれば ``ignisyeet aero --force`` で実行する（付けないと、できた表がそのまま使われる）。解き直されるのは、切れたケースと、ほかの失敗したケースと、SU2 の設定、``rans_base``、メッシュが前と違うケースで、それ以外の終わったケースは使われる（:ref:`sec-cfd-resume`）。繰り返すときは、``su2.log`` の終わりを添えて報告する。

関連
    :ref:`sec-cfd-int-convergence`

.. _IY-F125:

IY-F125
-------

重大度: エラー

メッセージ::

    error[IY-F125]: <surface_flow.vtk|surface_flow.csv> is incomplete: <reason>; SU2 was stopped while it was writing the file, or the disk is full. The case is solved again when the table is built again (`ignisyeet aero --force` if the run wrote a table)
    error[IY-F125]: <surface_flow.vtk|surface_flow.csv> is missing: SU2 writes it when it finishes; SU2 was stopped while it was writing the file, or the disk is full. The case is solved again when the table is built again (`ignisyeet aero --force` if the run wrote a table)

意味
    ケースの最後に SU2 が残した壁面の出力（``surface_flow.vtk`` または ``surface_flow.csv``）が途中で切れている。2 行目は、終わるよう頼んだ（または止めた）SU2 が、最後の書き込みでこのファイルを残さなかったときである。VTK は点、セル、各量の値の数が先頭に書かれ、それと実際の数が一致しなければならない。CSV は VTK の点の数だけの行を持ち、最後が改行で終わらなければならない。切れたファイルは壁面の :math:`y^+` の確認にも、:math:`C_p` の読み取りにも使わない。ケースは失敗扱いで、結果の表は周囲のケースで補われる。

主な原因
    SU2 が書き込みの途中で止められた。ディスクの空きがなくなった。

対処
    ディスクの空きを確かめて再実行する。表ができていれば ``ignisyeet aero --force`` で実行する（付けないと、できた表がそのまま使われる）。解き直されるのは、切れたケースと、ほかの失敗したケースと、SU2 の設定、``rans_base``、メッシュが前と違うケースで、それ以外の終わったケースは使われる（:ref:`sec-cfd-resume`）。

関連
    :ref:`sec-cfd-int-convergence`

.. _IY-F501:

IY-F501
-------

重大度: ワーニング

メッセージ::

    warning[IY-F501]: SU2 <a>.<b>.<c> found; the documentation and validation are pinned to SU2 8.3.0, results may differ

意味
    SU2 のバージョンが 8.3.x ではない。

主な原因
    別バージョンの SU2 を使っている。

対処
    8.3.0 を導入するか、結果の差に注意する。

関連
    :ref:`sec-cfd-native`

.. _IY-F502:

IY-F502
-------

重大度: ワーニング

メッセージ::

    warning[IY-F502]: cannot read the SU2 version from "<banner>"; the documentation and validation are pinned to SU2 8.3.0

意味
    SU2 の出力からバージョンを読み取れない。

主な原因
    想定外の出力形式である。

対処
    ``SU2_CFD --help`` を確認する。

関連
    :ref:`sec-cfd-native`

.. _IY-F503:

IY-F503
-------

重大度: ワーニング

メッセージ::

    warning[IY-F503]: <SU2_CFD> was compiled for the CPU "<built>" but this machine has "<current>"; it may stop with an illegal instruction. Run `install.sh --cfd --force` here to rebuild it, or `install.sh --cfd --su2-binary` for the portable conda-forge SU2

意味
    ソースからビルドした SU2 が、現在とは別の CPU 向けである。

主な原因
    ビルドした計算機と違う計算機で実行している。

対処
    ``install.sh --cfd --force`` で再ビルドするか ``--su2-binary`` を使う。

関連
    :ref:`sec-cfd-native`

.. _IY-F504:

IY-F504
-------

重大度: ワーニング

メッセージ::

    warning[IY-F504]: roll damping at M=<M>: using the Barrowman Clp (<value>): <reason>

意味
    そのマッハ数のロール減衰を CFD から得られず、Barrowman の値を使う。このワーニングは画面には出ず、``cfd_report.json`` の ``warnings`` に入る（Mach 数ごとの採用元は ``clp``）。

主な原因
    ロール用ケースが失敗した。

対処
    理由を確認する。

関連
    :ref:`sec-cfd-roll-cases`、:ref:`sec-cfd-roll-post`

.. _IY-F505:

IY-F505
-------

重大度: ワーニング

メッセージ::

    warning[IY-F505]: RANS: some cases have no per-marker CFx columns; the table takes the base from CFD for all of them

意味
    RANS のケースの履歴に、境界ごとの軸力の列（壁面の ``CFx(wall)`` と底面の ``CFx(base)``\ 。``CFx@wall`` の形も読む）がないケースがある。そのケースの軸力は底面を含む全体の力なので、モデルの底面抗力を足すと底面を二重に数える。そこで、すべてのケースで底面抗力を CFD から取る。``rans_base = "model"`` でも表の底面抗力は CFD の底面の力になり、表を作るときに :ref:`IY-F548 <IY-F548>` が出て、その理由にこのコードが示される。列のないケースについては :ref:`IY-F506 <IY-F506>` も出る。すべてのケースで列がないときは、このワーニングは出ず、IY-F506 だけが出る。
    このワーニングは画面には出ず、``cfd_report.json`` の ``warnings`` に入る。

主な原因
    SU2 が境界ごとの空力係数を履歴に書かなかった。RANS のケースは、壁面と底面の境界ごとの空力係数を履歴に書くように SU2 を設定する。その列を上の名前で書くのは、インストーラが入れる SU2 8.3.0 である。別の版の SU2（``aero.cfd.su2``、``aero.cfd.prefix``、環境変数で指定したもの）では、列の名前や有無が変わることがある。

対処
    インストーラの SU2 8.3.0 を使い、列のなかったケースのディレクトリの ``done.json`` を削除して ``ignisyeet aero --force`` を実行する（使う SU2 を変えても表の識別子は変わらないので、付けないと前の表がそのまま使われる）。そのケースだけが解き直され、境界ごとの列が書かれれば、底面抗力は ``rans_base`` の設定どおりになる。列のなかったケースは、``cfd_report.json`` の ``axial_breakdown`` で ``cfd_wall_ca`` が ``null`` の行である。

関連
    :ref:`sec-cfd-rans-use`、:ref:`sec-cfd-base-check`

.. _IY-F506:

IY-F506
-------

重大度: ワーニング

メッセージ::

    warning[IY-F506]: RANS: the history has no per-marker CFx(wall) column; the axial force is the monitored total, which includes the base cap

意味
    RANS のケースの履歴に、壁面の ``CFx(wall)`` の列（境界ごとの軸力の列）がない。そのケースの軸力は、底面を含む全体の力である。すべてのケースで列がないときはこのワーニングだけが出て、一部のケースだけのときは :ref:`IY-F505 <IY-F505>` も出る。
    底面抗力は、どちらの設定でも CFD が底面に積分した力になる。``rans_base = "model"``\ （既定）では、モデルの底面抗力を足すと底面を二重に数えるので足さず、表の底面抗力は CFD の底面の力になり、表を作るときに :ref:`IY-F548 <IY-F548>` が、その表を使う飛翔では :ref:`IY-O553 <IY-O553>` が出る。その理由には、すべてのケースで列がないときはこのコードが、一部のケースだけのときは IY-F505 が示される。
    ``rans_base = "cfd"`` では、表の底面抗力は設定どおり CFD の底面の力である。ただし、壁面と底面の力が分かれていないので、``cfd_report.json`` の ``axial_breakdown`` の ``cfd_wall_ca`` と ``cfd_base_ca`` は ``null`` で、底面の力の相互比較（:ref:`sec-cfd-base-check`）には CFD の底面の力の値がなく、``cfd-gci`` は壁面と底面の軸力（``ca_wall``、``ca_base``）を求めない。
    このワーニングは画面には出ず、``cfd_report.json`` の ``warnings`` に入る。

主な原因
    SU2 が境界ごとの空力係数を履歴に書かなかった。インストーラの SU2 8.3.0 以外の版の SU2 では、列の名前や有無が変わることがある（:ref:`IY-F505 <IY-F505>`）。

対処
    :ref:`IY-F505 <IY-F505>` と同じである。インストーラの SU2 8.3.0 を使い、列のなかったケース（``axial_breakdown`` で ``cfd_wall_ca`` が ``null`` の行。すべてのケースで列がないときは全ケース）のディレクトリの ``done.json`` を削除して ``ignisyeet aero --force`` を実行する。列が書かれれば、底面抗力は ``rans_base`` の設定どおりになる。

関連
    :ref:`sec-cfd-rans-use`、:ref:`sec-cfd-base-check`

.. _IY-F507:

IY-F507
-------

重大度: ワーニング

メッセージ::

    warning[IY-F507]: the table is held at its M = <M> values above | below M = <M> (no Mach extrapolation of the CFD data)

意味
    CFD の最大（最小）マッハ数の外側では、端の値を保持する。このワーニングは画面には出ず、``cfd_report.json`` の ``warnings`` に入る（境界の Mach 数は ``mach_clamped_above`` と ``mach_clamped_below``）。

主な原因
    計算したマッハ数の範囲がテーブルの範囲より狭い。

対処
    範囲を広げて計算する。

関連
    :ref:`sec-cfd-table-build`

.. _IY-F508:

IY-F508
-------

重大度: ワーニング

メッセージ::

    warning[IY-F508]: <n> RANS case(s) accepted with a stalled residual, not converged (coefficients averaged over two windows; a stalled residual needs only <x> orders below the reference, convergence <y>): <cases>; check them in cfd_cases.csv (rans_verdict, residual_drop)

意味
    残差が止まったまま受け入れた RANS ケースがある。係数は二つの窓の平均である。このケースは、履歴の分類が ``converged`` でも収束したケースとは数えず、依存する係数表のノードは ``stalled`` の状態を持つ（:ref:`sec-aero-quality`）。

主な原因
    残差が基準まで下がりきらずに止まった。または、残差は十分に下がったが、係数が一定にならなかった（分類の ``reason`` の文で分かる）。

対処
    cfd_cases.csv で該当ケースを確認する。

関連
    :ref:`sec-cfd-int-rans-accept`

.. _IY-F509:

IY-F509
-------

重大度: ワーニング

メッセージ::

    warning[IY-F509]: zero-angle asymmetry at M=<M>: <force> at alpha = beta = 0 (<x> % of CN at <a> deg = <cn>)<hint>; <fate>

意味
    迎角 0 度で、対称な機体なら 0 になる横力が出ている。このワーニングは画面には出ず、``cfd_report.json`` の ``warnings`` に入る（Mach 数ごとの値は ``zero_angle``）。

主な原因
    フィンの分解能不足、底面の非対称な後流、メッシュの非対称。

対処
    メッシュを細かくする、alpha_mode = "mirror" か "offset" にする。

関連
    :ref:`sec-cfd-alpha-mode`

.. _IY-F510:

IY-F510
-------

重大度: ワーニング

メッセージ::

    warning[IY-F510]: base_treatment = flat: the flat base is kept; the inviscid flow behind it is ill-posed, so the Euler solution is likely not to converge (cases that do not converge fail); the base is not integrated, the base drag comes from the empirical base term

意味
    Euler で平らな底面をそのまま使う。

主な原因
    base_treatment = "flat" の指定。

対処
    収束しないときは base_treatment = "fairing" を試す。

関連
    :ref:`sec-cfd-stl-base`

.. _IY-F511:

IY-F511
-------

重大度: ワーニング

メッセージ::

    warning[IY-F511]: base_treatment = fairing: the <input STL|CAD shape> is MODIFIED, a closed cone of <n> base radii (cut at 10 % of the base radius) is united with the body behind the base; the base is not integrated, the base drag comes from the empirical base term

意味
    底面の後ろに円錐を融合するため、形状を変更する。

主な原因
    base_treatment = "fairing" の指定。

対処
    対応は不要である。

関連
    :ref:`sec-cfd-stl-base`、:ref:`sec-cfd-fairing`

.. _IY-F512:

IY-F512
-------

重大度: ワーニング

メッセージ::

    warning[IY-F512]: the CAD file holds <n> disjoint solids; all of them are walls of the CFD mesh

意味
    CAD ファイルに離れた複数のソリッドがあり、すべてが壁になる。``aero`` では画面に出ず、``cfd_report.json`` の ``warnings`` と ``step`` の ``warnings`` に入る。``cfd-check --mesh`` では、CAD の壁面の報告の中に出る。

主な原因
    別部品を含んだまま書き出した。

対処
    不要な部品を除いて書き出す。

関連
    :ref:`sec-cfd-step`

.. _IY-F513:

IY-F513
-------

重大度: ワーニング

メッセージ::

    warning[IY-F513]: geometry error <e> m exceeds half the wall size (<w> m)

意味
    壁面の形状誤差が wall_size の半分を超えている（失敗の閾値は max_geometry_error）。このワーニングは画面には出ず、``cfd_report.json`` の ``warnings`` と、``fidelity`` の ``fidelity``\ （``stl_fidelity.json`` と同じ内容）の ``warnings`` に入る。``cfd-check --mesh`` の形状の忠実度の報告には、誤差の値が出る。

主な原因
    wall_size に対して形状が細かい。

対処
    wall_size を小さくするか stl_remesh を見直す。

関連
    :ref:`sec-cfd-fidelity`

.. _IY-F514:

IY-F514
-------

重大度: ワーニング

メッセージ::

    warning[IY-F514]: aero.cfd: mesh quality[ (mesh of M=<Mach>)]: <n> of <N> tetrahedra (<fraction>) have a SICN below 0.01 (smallest <value>; <m> are below 0.05): flat tetrahedra make the discretisation error of their neighbourhood larger than the cell size says; compare these counts between the levels of a grid study

意味
    SICN（1 が理想の形、0 に近いほど平らにつぶれた形）が 0.01 を下回る四面体の割合が、10 万分の 1 を超える。計算は止まらない。その四面体のまわりの離散化誤差は、セルの大きさから期待するよりも大きくなりうる。
    最小の SICN は 1 個のセルの値なので、警告の判定には使わず、数だけを示す。
    RANS は Mach 数ごとにメッシュを作るので、メッシュごとに判定し、``(mesh of M=<Mach>)`` でどの Mach 数のメッシュかを示す。

主な原因
    扁平な四面体が、層の上面やフィンの縁のように形状が細かく変わる場所にできた。Basic Finner の RANS では、SICN の最も小さい四面体が、層の上面にあるフィンの前縁の手前の扁平な四面体で、:ref:`IY-F515 <IY-F515>` の最大の比をつくる四面体と同じだった。

対処
    ``mesh_stats.json`` の ``quality_counts``\ （``sicn_below_0_01``、``sicn_below_0_05``、``sicn_min``）を段ごとに比べる。格子収束を調べるときは、細かい段で扁平な四面体の割合が増えていないことを確かめる。

関連
    :ref:`sec-cfd-size-factor`

.. _IY-F515:

IY-F515
-------

重大度: ワーニング

メッセージ::

    warning[IY-F515]: aero.cfd: mesh quality[ (mesh of M=<Mach>)]: at <n> of <N> faces at the top of the prism layer (<fraction>) the height of the tetrahedron on the face and the height of the last prism layer differ by a factor of more than 100 (largest <value>; 99.9 % of the faces are within <value>): the extremes are single flat tetrahedra on the layer top, observed in front of the leading edge of the fins

意味
    RANS のプリズム層の上面の面で、その上の四面体の高さと最後の層の高さが 100 倍を超えて違う面の割合が、1 万分の 1 を超える。比は大きいほうを小さいほうで割った値で、どちらが大きい場合も含む。計算は止まらない。
    最大の比は 1 個のセルの値なので、警告の判定には使わず、値だけを示す。
    Mach 数ごとにメッシュを作る RANS では、メッシュごとに判定し、``(mesh of M=<Mach>)`` でどの Mach 数のメッシュかを示す。

主な原因
    層の上面の三角形に、扁平な四面体が付いた。Basic Finner では、フィンの前縁の手前で、高さが最後の層の高さよりずっと低い（数百分の一）四面体が、最大の比をつくっていた。層の上面の大部分では比は 2 前後で、99.9 % の面は約 10 以内である。

対処
    ``mesh_stats.json`` の ``quality_counts``\ （``bl_top_faces_above_100``、``bl_top_ratio_p99_9``、``bl_top_ratio_max``）を段ごとに比べる。扁平な四面体は :ref:`IY-F514 <IY-F514>` にも数えられる。

関連
    :ref:`sec-cfd-size-factor`

.. _IY-F516:

IY-F516
-------

重大度: ワーニング

メッセージ::

    warning[IY-F516]: aero.cfd: RANS mesh of M = <Mach>: the fin-tip edge refinement (<size> mm on <n> tip face(s)) is not used, the mesh is made without it: <reason>; the normal force of the fins then has the larger discretisation error of the coarser tip edges

意味
    RANS の CAD のモデルのメッシュで、フィンの翼端の面の縁を細かくしたメッシュが使えなかったので、その Mach 数では細かくしないメッシュで解く。計算は止まらない。
    ``<reason>`` は理由で、細かくしたメッシュが品質の条件を満たさない（層の上面の大きさの比の 99 % 値、比が 10 を超える面の割合、翼端の近くの四面体の SICN の最小値のどれか）、gmsh がすべての試行で異常終了した、メモリが足りなかった、ほかの理由でメッシュができなかった、のどれかである。
    その Mach 数のフィンの法線力には、翼端の縁の要素の大きさによる離散化の誤差が、細かくしたメッシュより大きく残る（:ref:`sec-lim-cfd-open`）。
    同じ形状と設定では同じ結果になるので、やり直しても同じ Mach 数で同じ警告が出る。

主な原因
    翼端の面の縁の要素が層の上面の四面体に比べて小さすぎ、層の上面で大きさが急に変わった。または gmsh の四面体の生成が、細かくした縁のまわりで異常終了した。

対処
    警告が出た Mach 数の法線力は、細かくしたメッシュより翼端の解像度の誤差が大きいものとして扱う。係数表の ``provenance`` と ``cfd_report.json`` の Mach 数ごとのメッシュの記録に、どの Mach 数で細かくしなかったかが残り、``ignisyeet report`` のレポートの空力の節にも示される。``wall_size`` を少し変えると、gmsh の結果が変わってメッシュができることがある。``size_factor`` の段の列で一部の段だけに出たときは、``cfd-gci`` はその Mach 数の段の組を同じ問題とみなさない（:ref:`IY-F547 <IY-F547>`。段の列での対処もそこにある）。

関連
    :ref:`sec-cfd-tip-edges`

.. _IY-F520:

IY-F520
-------

重大度: ワーニング

メッセージ::

    warning[IY-F520]: unconverged: <reason>; coefficients averaged over the last <n> iterations

意味
    残差が止まったままケースを受け入れた。RANS では、停滞の判定（残差が基準から下がって止まり、係数が 2 窓にわたって動かない）が成り立った。Euler では、履歴の分類が ``stalled`` か ``limit_cycle`` になり、係数が 2 窓にわたって動かなかったので、その場で止めた。係数は 2 窓の平均である。このケースは、履歴の分類が ``converged`` でも収束したケースとは数えず、依存する係数表のノードは ``stalled`` の状態を持つ（:ref:`sec-aero-quality`）。

主な原因
    残差が基準まで下がらずに止まった。または、残差は十分に下がったが、係数が一定にならなかった（分類の ``reason`` の文で分かる）。

対処
    cfd_cases.csv を確認する。

関連
    :ref:`sec-cfd-int-rans-accept`、:ref:`sec-cfd-int-convergence`

.. _IY-F521:

IY-F521
-------

重大度: ワーニング

メッセージ::

    warning[IY-F521]: limit cycle: coefficients averaged over the last <n> iterations

意味
    係数が周期的に振動するため、窓で平均した。このケースは、履歴の分類が ``converged`` でも収束したケースとは数えず、依存する係数表のノードは ``limit_cycle`` の状態を持つ（:ref:`sec-aero-quality`）。

主な原因
    底面後流などの非定常性。

対処
    cfd_cases.csv で係数のばらつきを確かめる。飛翔で空力の効く範囲にあるケースなら、そのノードを使った ``sim`` と ``dispersion`` は終了ステータス 3 で終わる（:ref:`IY-O034 <IY-O034>`）。

関連
    :ref:`sec-cfd-int-rans-accept`

.. _IY-F522:

IY-F522
-------

重大度: ワーニング

メッセージ::

    warning[IY-F522]: wall y+ P95 = <y> exceeds <max> (target yplus = <t>): the first cell is too thick for the resolved wall

意味
    壁面 y+ の 95 パーセンタイルが上限を超えている。

主な原因
    第 1 層が厚すぎる。

対処
    yplus を下げる。

関連
    :ref:`sec-cfd-prism`

.. _IY-F523:

IY-F523
-------

重大度: ワーニング

メッセージ::

    warning[IY-F523]: wall y+ not checked: no Y_Plus in surface_flow.vtk

意味
    surface_flow.vtk に Y_Plus がなく y+ を確認していない。

主な原因
    SU2 の出力設定。

対処
    対応は不要である。

関連
    :ref:`sec-cfd-prism`

.. _IY-F524:

IY-F524
-------

重大度: ワーニング

メッセージ::

    warning[IY-F524]: the coefficients still trend or oscillate at the end (<n> iterations): their range over the last stable_window iterations or their change extrapolated from the residual decay exceeds <x> % of the force scale (centre of pressure: <y> body lengths); coefficients averaged over the last <m> iterations

意味
    Euler のケースを受け入れたが、係数がまだ動いている。

主な原因
    反復が足りない。

対処
    iterations を増やす。

関連
    :ref:`sec-cfd-int-convergence`

.. _IY-F525:

IY-F525
-------

重大度: ワーニング

メッセージ::

    warning[IY-F525]: the warm start failed (<reason>); solved again from the freestream

意味
    前のケースからの暖機起動が失敗し、一様流から計算し直した。

主な原因
    暖機元の解が合わなかった。

対処
    対応は不要である。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F526:

IY-F526
-------

重大度: ワーニング

メッセージ::

    warning[IY-F526]: the first-order startup diverged (<reason>); repeated once with the adaptive CFL capped at <a> instead of <b> (the SA equation stays at <c> of the flow CFL); the second-order stage keeps these settings

意味
    1 次精度の立ち上げが発散したので、CFL を抑えてやり直した。

主な原因
    メッシュ品質や条件が厳しい。

対処
    対応は不要である。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F527:

IY-F527
-------

重大度: ワーニング

メッセージ::

    warning[IY-F527]: the second-order stage diverged (<reason>); repeated once from the first-order solution with the adaptive CFL capped at <a> instead of <b> and the SA equation at <c> of the flow CFL instead of 1

意味
    2 次精度の段が発散したので、CFL を抑えてやり直した。

主な原因
    メッシュ品質や条件が厳しい。

対処
    対応は不要である。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F528:

IY-F528
-------

重大度: ワーニング

メッセージ::

    warning[IY-F528]: <n> of <total> cases are not converged: <k> unfinished (<cases>); <k> stalled (<cases>); <k> limit_cycle (<cases>); <k> diverged (<cases>); their coefficients carry an iterative error, see convergence, worst_equation and worst_equation_drop in cfd_cases.csv and convergence in cfd_report.json

意味
    履歴の分類が収束していないケースがある。残差がまだ下がっていた（unfinished）、収束の手前で残差が止まった（stalled）、残差が止まって係数が周期的に振動している（limit_cycle）、解が発散した（diverged）のいずれかである。括弧の中はケースのディレクトリ名で、6 件を超えると残りは件数で示す。
    このワーニングが数えるのは分類だけである。分類が ``converged`` でも、停滞（:ref:`IY-F508 <IY-F508>`）、振動、受け入れ（未収束）の判定で受け入れた RANS のケースは収束していないケースで、係数表のノードにもそう引き継がれるが、この一覧には入らない。その数は実行の最後の ``CFD`` の完了の行（プレーンモードでは ``Aero table: CFD`` の行）の ``unconverged`` に、名前は ``cfd_report.json`` の ``unconverged_cases`` にある（:ref:`sec-aero-quality`）。

主な原因
    反復の上限か時間の上限に達した。残差が下がりきらないまま止まった。底面の後流などの非定常な流れで係数が振動している。メッシュの品質や条件が厳しく、解が発散した。

対処
    cfd_cases.csv の ``convergence`` と ``worst_equation`` で、ケースごとの状態と、下がりの足りない方程式を確かめる。``iterations`` を増やす、``cfl`` を下げる、メッシュを見直して再実行する。収束していないケースの係数は、反復の誤差を含むものとして扱う。

関連
    :ref:`sec-cfd-int-classification`

.. _IY-F529:

IY-F529
-------

重大度: ワーニング

メッセージ::

    warning[IY-F529]: not converged at the end of the run (<iteration limit|timeout|SU2 convergence stop>): classified <unfinished|stalled|limit_cycle|converged>: <reason>; coefficients averaged over the last <n> iterations

意味
    反復の上限、時間の上限、または SU2 自身の停止まで、早期終了の条件を満たさなかったが、履歴の分類が ``converged``、``unfinished``、``stalled``、``limit_cycle`` のいずれかだったので、ケースを受け入れた。係数は最後の反復の平均で（Euler は反復数の 1/4、2 以上 100 以下。RANS は ``stable_window`` 反復）、``done.json`` の ``convergence`` に分類の根拠が残る。係数表の該当するノードの状態は、Euler のケースでは分類で、分類が ``converged`` なら収束している。RANS のケース（``rans_verdict`` が ``not_converged``）は、分類が ``converged`` でも収束したケースとは数えず、ノードは ``unfinished``\ （分類がそれより悪ければその分類）の状態を持つ（:ref:`sec-aero-quality`）。

主な原因
    反復が足りない。残差が下がりきらないまま止まった。係数が周期的に振動している。収束と分類されても、残差の目標に達していない、または係数がまだ動いている。

対処
    ``reason`` が示す方程式や係数を確かめ、``iterations`` を増やして再実行する。収束していないケースの係数は、反復の誤差を含むものとして扱う。

関連
    :ref:`sec-cfd-int-convergence`、:ref:`sec-cfd-int-classification`

.. _IY-F530:

IY-F530
-------

重大度: ワーニング

メッセージ::

    warning[IY-F530]: the stop rule is met at iteration <n>, but the SU2 processes cannot be found among the children of the MPI launcher; SU2 runs on to its end
    warning[IY-F530]: stopped at iteration <n> by the stop rule, but the SU2 processes could not be found among the children of the MPI launcher to ask them to finish; SU2 ran on to iteration <m>. The case is judged at iteration <n>; its restart and surface files are those of the end of the run
    warning[IY-F530]: <k> of <total> cases ran past their stop decision because the SU2 processes could not be found among the children of the MPI launcher: <x> iterations more than decided in all

意味
    早期終了の条件を満たしたが、SU2 に終了を頼めなかった。SU2 に終わりを頼むときは、MPI の起動プログラム（``mpirun``）ではなく、SU2 のプロセスだけに知らせる。起動プログラムに知らせると、ジョブ全体が中断され、SU2 が出力ファイルを書いている途中で止められるからである。SU2 のプロセスが起動プログラムの下に見つからなかったので、SU2 は反復の上限まで走った。ケースは判断した反復の係数で扱い、リスタートファイルと壁面の出力ファイルは走りきったときのものになる。1 行目は判断した時点にすぐ出る。2 行目はケースが終わったときに出て、``done.json`` に残る。3 行目は実行の最後に出て、ケースごとの行（``case <名前>: decided at iteration <n>, ran to iteration <m>``）とともに ``cfd_report.json`` の ``warnings`` に入る。ケースごとの行は画面には出ず、``cfd_report.json`` にだけ入る。余分な反復の数が、余分な計算時間の目安である。

主な原因
    SU2 の実行ファイルの名前が、設定した ``aero.cfd.su2`` のファイル名と違う（起動用のスクリプトを挟んでいる）。プロセスの一覧を読めない環境である。

対処
    ``aero.cfd.su2`` に SU2_CFD の実行ファイルそのものを指定する。

関連
    :ref:`sec-cfd-int-convergence`

.. _IY-F531:

IY-F531
-------

重大度: ワーニング

メッセージ::

    warning[IY-F531]: SU2 exited with <status> after it was asked to finish; its output files passed the checks
    warning[IY-F531]: SU2 was killed: it did not exit within <s> s of the request to finish (or the time limit was reached without a process to ask); its output files passed the checks, which cannot see a part of a restart file that was never written

意味
    終わるよう頼んだ SU2 が、正常に（終了ステータス 0 で）終わらなかった。出力ファイルは確認を通っているので、ケースは受け入れられる。1 行目は SU2 が 0 以外の終了ステータスで終わった場合、2 行目は待っても終わらず、強制的に止めた場合である。強制的に止めたときの出力ファイルは、大きさの確認では見つからない欠けを持つことがある。

主な原因
    SU2 が最後の書き込みの後でエラーになった。MPI の終了処理が失敗した。ファイルの書き込みが遅く、待つ時間（300 秒）に収まらなかった。

対処
    ``su2.log`` の終わりを読む。強制的に止めたケースは、そのケースの ``done.json`` を削除して ``ignisyeet aero --force`` を実行し、解き直す。同じ実行の中でそのケースの ``restart.dat`` から暖機起動した後続のケース（結果の表の ``warm_start`` が真で、同じ Mach 数の隣の迎角や横滑り角のケース）はそのリスタートファイルを読んでいて、その結果を残しているので、それらの ``done.json`` も削除する。

関連
    :ref:`sec-cfd-int-convergence`

.. _IY-F532:

IY-F532
-------

重大度: ワーニング

メッセージ::

    warning[IY-F532]: the warm start was not used (<reason>); solved again from the freestream
    warning[IY-F532]: the first-order startup restart was not used (<reason>); the startup is run again

意味
    リスタートファイルが、このケースと違う定式化で書かれているか、定式化の記録がなかった（無次元の計算では、記録のないファイルを使わない）。SU2 は読み込むときに単位を換算しないので、使うと壊れた初期値になる。前のケースからの暖機起動は、一様流から解き直した。起動の段の解は、起動からやり直した。理由には、記録された定式化と、このケースの ``REF_DIMENSIONALIZATION`` が書かれる。

主な原因
    ``nondimensional`` の違う設定で作ったケースのディレクトリを、作業ディレクトリにコピーした。定式化は、リスタートファイルの横の記録ファイル（``restart.dat.formulation``、``restart_startup.dat.formulation``）にあり、ファイルの中身は見ない。そのため、記録ファイルごとコピーしたときと、無次元の計算で記録のないリスタートファイルを置いたときに、この警告が出る。
    次の場合は検出されない。記録ファイルを残したままリスタートファイルだけを差し替えたとき（記録の定式化のファイルとして読まれる）。SI 単位の計算に、記録のない無次元のリスタートファイルを置いたとき（記録のないファイルは SI 単位の解として読まれる）。
    設定を変えて通常どおり実行し直したときは、終わったケースが使われず、リスタートファイルも記録も書き直されるので、この警告は出ない。

対処
    対応は不要である。解き直したケースは、一様流から始めた結果として扱われる。警告を出さないようにするには、手で入れたリスタートファイルを、記録ファイルとともに取り除く。リスタートファイルを入れる場合は、同じ定式化の実行が書いたものを、記録ファイルとともに入れる。

関連
    :ref:`sec-cfd-int-rans-stages`

.. _IY-F535:

IY-F535
-------

重大度: ワーニング

メッセージ::

    warning[IY-F535]: the cold start stalled <d> orders below the peak of its startup (a converged case needs 3); solved again from the converged case <case>: converged; CA differs by <x> % of the force scale, CN by <y> %, the centre of pressure by <z> body lengths (tolerances 0.5 % of the force scale and 0.002 body lengths)

意味
    RANS の停滞したケースを、同じ Mach 数で迎角が最も近い収束したケース ``<case>``\ （同じ距離に二つあれば迎角の大きい方）の解から 2 次精度の段だけ解き直し、その結果をこのケースの結果にした。解き直しは通常の規則で収束と判定され、係数も停滞した結果と許容（力の大きさの 0.5 %、圧力中心は機体長の 0.002。法線力が小さいときはモーメント）以内で一致した。
    上のメッセージは、一様流から始めたケースが、密度の残差を起動の段の最大値から 3 桁下げられずに停滞したときのものである。下がりは、停滞の判定が測る直近の窓の中央値と、収束の判定が測る直近 20 反復の最大値の小さい方で、``<d>`` はその値である。起動の段の最大値は 2 次精度の段で残差が下がりきる値の 2〜3 桁上にしかないので、収束の条件に届かない。``recheck_stalls = "any"`` でほかの停滞したケースを解き直したときは、頭が ``the cold start stalled;`` または ``the warm start stalled;`` になる（:ref:`cfg-aero-cfd-recheck_stalls`）。
    迎角 0 のケースで、表がその法線力とモーメントを使わないとき（``recheck_match = "table"``、:ref:`cfg-aero-cfd-recheck_match`）は、軸力だけを比べる。メッセージは ``CA differs by <x> % of the force scale; the table does not read the normal force and moment of this case (every angle of its Mach number has a result at both signs), so they are not compared: CN differs by <y> % ...`` となり、比べなかった差も載る。
    停滞したケースのファイルは、一様流から始めたケースなら ``case_cold.cfg``、``su2_cold.log``、``history_cold.csv``、``history_startup_cold.csv``、``surface_flow_cold.csv``、``surface_flow_cold.vtk``、``done_cold.json``、隣のケースの解から始めたケースなら ``case_stalled.cfg``、``su2_stalled.log``、``history_stalled.csv``、``surface_flow_stalled.csv``、``surface_flow_stalled.vtk``、``done_stalled.json`` として残る。
    隣のケースは、停滞したケースと同じ連鎖の解から始めているので、一致は、解が始め方によらないことまでは示さない。

対処
    対応は不要である。

関連
    :ref:`IY-F536 <IY-F536>`、:ref:`sec-cfd-int-rans-accept`

.. _IY-F536:

IY-F536
-------

重大度: ワーニング

メッセージ::

    warning[IY-F536]: the cold start stalled <d> orders below the peak of its startup (a converged case needs 3); solved again from the converged case <case>: <reason>; the cold result is kept

意味
    :ref:`IY-F535 <IY-F535>` と同じく、停滞したケースを隣の収束したケースから解き直したが、解き直しを採らなかった。理由に、解き直しが収束しなかったこと、収束しても係数が許容を超えて違ったこと（差の数値が出る）、または ``recheck_stalls = "cold"`` では隣のケースの解から始めたケースの解き直しを採らないこと（``recheck_stalls = "cold" does not take the re-solve of a warm start``）が出る。ケースの結果は停滞した結果のままで、係数表のノードは ``stalled`` の状態を持つ。隣のケースの解から始めたケースでは、末尾が ``the stalled result is kept`` になる。解き直しのファイルは ``case_warm.cfg``、``su2_warm.log``、``history_warm.csv``、``surface_flow_warm.csv``、``surface_flow_warm.vtk``、``done_warm.json`` として残る。
    前の実行で確かめたケースは、次に表を作るときに、解き直さずに今の ``recheck_stalls`` と ``recheck_match`` で判定し直す。採るかどうかが変われば、残っている二つの結果のうち採る方がそのケースの結果になり、警告もそれに合わせて :ref:`IY-F535 <IY-F535>` か IY-F536 になる。

主な原因
    係数が違うときは、解が始め方によって違うところに落ち着いた（流れが一つに定まらない）か、停滞した結果の係数がまだ動いていた。

対処
    二つの履歴を比べる。``iterations`` を増やしても係数が動き続けるなら、その Mach 数と迎角の結果は使わないか、メッシュを見直す。

関連
    :ref:`IY-F535 <IY-F535>`、:ref:`cfg-aero-cfd-recheck_stalls`、:ref:`cfg-aero-cfd-recheck_match`、:ref:`sec-cfd-int-rans-accept`

.. _IY-F537:

IY-F537
-------

重大度: ワーニング

メッセージ::

    warning[IY-F537]: classified <status> on the scales its coefficients enter the table with (<reason>); on its own scales the run was classified <status> (<reason>)

意味
    Euler のケースを、係数が表に入るときの大きさで分類し直したら、計算のときの分類（ケース自身の力の大きさで比べた分類）と違う状態になった。軸力は表がそのノードに持つ軸力係数と比べ、``alpha_mode`` が ``mirror`` か ``offset`` の迎角 0 のケースでは、法線力とモーメントを同じ Mach 数で最も小さい正の迎角のケースの大きさで比べる（:ref:`sec-cfd-int-classification`）。ケースの状態、係数表のノードの状態、収束していないケースの数は、分類し直した状態をとる。係数とケースの ``done.json`` は計算のときのままである。

主な原因
    迎角 0 の Euler のケースで、圧力による小さな軸力や、ほぼ 0 の法線力とモーメントの揺れが、ケース自身の力の大きさに対しては許容を超えたが、表に入るときの大きさに対しては許容の内だった。

対処
    対処は要らない。理由の数値で、どの係数がどれだけ揺れていたかを確かめられる。

関連
    :ref:`IY-F528 <IY-F528>`、:ref:`IY-F529 <IY-F529>`、:ref:`sec-cfd-int-classification`

.. _IY-F540:

IY-F540
-------

重大度: ワーニング

メッセージ::

    warning[IY-F540]: refinement ratio <name> = <r> is below 1.3: Celik et al. recommend a ratio of at least 1.3 for an observed order to be reliable

意味
    隣り合う 2 つの段の細かさの比が 1.3 を下回る。1.1 以上なので格子収束指標は求めるが、差が小さく、反復の誤差や丸めの影響を受けやすいので、観測された次数の信頼性が下がる。

主な原因
    段の倍率を、セル数が約 2 倍ずつ増える :math:`2^{-1/3}`\ （比 1.26）にした。

対処
    比が 1.3 以上になるように、段の倍率の間隔を広げる。

関連
    :ref:`sec-cfd-gci-run`

.. _IY-F541:

IY-F541
-------

重大度: ワーニング

メッセージ::

    warning[IY-F541]: observed order <p> (<nominal|measured> ratios) differs from the formal order 2 by more than 1

意味
    観測された次数が 0.5 から 3 の範囲内にあるが、スキームの形式的な次数 2 から 1 を超えて離れている（1 未満）。格子収束指標は求めるが、解が漸近範囲に入っていないか、誤差に離散化以外の成分がある可能性がある。

主な原因
    衝撃波や特異点の近くの量。壁面の薄い領域に支配される量。

対処
    次数が小さい量の GCI は大きめに出る。さらに細かい段を加えて、漸近範囲の確認（G7）を行う。

関連
    :ref:`sec-cfd-gci`

.. _IY-F542:

IY-F542
-------

重大度: ワーニング

メッセージ::

    warning[IY-F542]: the prism layer band (0..T) is <x> % off the nominal ratio <r> between <DIR> and <DIR>: it is known not to follow size_factor exactly

意味
    プリズム層の中のセルの大きさの中央値の比が、公称の比から 5 % を超えて外れている。層の外側の帯がそろっていれば、相似の条件（G3）は満たされるとして続ける。

主な原因
    フィンの縁の細い帯と、厚さが形状で制限された柱が、倍率ほど細かくならない。

対処
    対応は不要である。層の中の細かさが段で異なることを承知して結果を読む。

関連
    :ref:`sec-cfd-size-factor`

.. _IY-F543:

IY-F543
-------

重大度: ワーニング

メッセージ::

    warning[IY-F543]: asymptotic range not tested: the series has fewer than 4 levels, so the GCI rests on the assumption that the levels are in the asymptotic range

意味
    段が 3 つなので、漸近範囲の条件（G7）を確かめていない。求めた格子収束指標には「asymptotic range not tested」の印が付く。3 つの段だけでは、GCI の比は必ず 1 になり、何も確かめられない。

主な原因
    3 つの段だけで実行した。

対処
    4 つ以上の段で実行すると、隣り合う 2 組の次数と GCI を比べて漸近範囲を確かめる。

関連
    :ref:`sec-cfd-gci`

.. _IY-F544:

IY-F544
-------

重大度: ワーニング

メッセージ::

    warning[IY-F544]: observed order <p> (<nominal|measured> ratios) is outside 0.5 to 3; the conservative rule uses p = <p'>, Fs = 3

意味
    観測された次数が 0.5 から 3 の範囲の外にある（0.25 から 10 の内側）。報告する GCI は出る。保守的な規則（安全係数 3、次数は 0.5 以上 2 以下）がその次数と安全係数を決めるためである。Celik らの GCI（``GCI_Celik``）は、この範囲の外では ``not computed (G6)`` とし、値を出さない。

主な原因
    衝撃波や特異点に支配された量、メッシュが漸近範囲に入っていない段、差が小さく反復の誤差の影響を受けやすい量。

対処
    報告する GCI は条件付きの推定のままである。さらに細かい段を加えて、次数と漸近範囲（G7）を確かめる。

関連
    :ref:`sec-cfd-gci`

.. _IY-F545:

IY-F545
-------

重大度: ワーニング

メッセージ::

    warning[IY-F545]: the reported GCI is <g> % of |f1|: the discretisation uncertainty exceeds the value itself, so this family does not establish even the sign of the quantity; refine further or treat the quantity as unresolved
    warning[IY-F545]: the least-squares uncertainty is <u> % of |f1|: the discretisation uncertainty exceeds the value itself, so this family does not establish even the sign of the quantity; refine further or treat the quantity as unresolved

意味
    報告する GCI（1 つ目の形）か、4 段以上での最小二乗の不確かさ（2 つ目の形、:ref:`sec-cfd-gci-ls`）が、最も細かい段の値の 100 % を超える。離散化の不確かさが値そのものより大きく、この段の組では値の符号も定まらない。この量は求まっていないものとして扱う。結果は ``computed`` のまま残り、GCI では ``result`` の欄に ``GCI above 100 % of f1: not resolved``、最小二乗では ``ls_flags`` の欄に ``U above 100 % of f1: not resolved`` が付く。終了ステータスは変わらない。

主な原因
    値が段の間の変化に比べて小さい量（0 に近い量）。次数が小さく、安全係数 3 と合わせて GCI が大きくなる。

対処
    さらに細かい段を加える。値が 0 に近い量は、絶対値の GCI（``gci_fine_abs``）か、量の単位の最小二乗の不確かさ（``ls_u_abs``）で扱う。

関連
    :ref:`sec-cfd-gci`

.. _IY-F546:

IY-F546
-------

重大度: ワーニング

メッセージ::

    warning[IY-F546]: the least-squares fit is poor (sigma = <s> is not below the data range parameter Delta = <d>): the values scatter as much as they change between the levels, so the uncertainty is <k> (3 sigma/Delta) times the error estimate, sigma and the scatter; check the similarity of the meshes and the iterative error

意味
    4 段以上での最小二乗の不確かさ（:ref:`sec-cfd-gci-ls`）で、選んだ当てはめの標準偏差 :math:`\sigma` が、段の間の平均の変化 :math:`\Delta_\phi` を下回らない。値のばらつきが段の間の変化と同じくらいあり、当てはめは列を表していない。不確かさは、安全係数の代わりに :math:`3\sigma/\Delta_\phi` を誤差の推定、:math:`\sigma`、最も細かい段のずれの和に掛けた値で、大きくなる。結果は ``computed`` のまま残り、``ls_flags`` の欄に ``poor fit: sigma >= Delta`` が付く。終了ステータスは変わらない。

主な原因
    段のメッシュが相似でない。反復の誤差が残っている。段が粗く、流れの特徴をとらえきれていない。

対処
    ``cfd-check --mesh`` で段のメッシュの相似を確かめ、反復を増やす。段を加えると、ばらつきと変化の比が確かめやすくなる。

関連
    :ref:`sec-cfd-gci-ls`

.. _IY-F547:

IY-F547
-------

重大度: ワーニング

メッセージ::

    warning[IY-F547]: the fin-tip edges of the meshes are refined on some levels and not on others (M <Mach>: <level> refined, <level> not refined, ...): the levels are different meshes, not one mesh refined by size_factor

意味
    ``cfd-gci`` で、ある Mach 数のメッシュのフィンの翼端の縁（:ref:`sec-cfd-tip-edges`）が、細かくした段と細かくしなかった段に分かれている。翼端の縁を細かくできないメッシュは細かくしないメッシュに代わるので、同じ設定の段でも Mach 数ごとに分かれることがある。段の差に ``size_factor`` 以外の違いが混ざるので、その Mach 数の量では同じ問題の条件（G2）を満たさないものとし、その 3 段の格子収束指標は求めない（終了ステータスは :ref:`IY-O048 <IY-O048>` の 3）。ほかの Mach 数の量は、その Mach 数のメッシュの翼端の縁で判断する。細かくしなかったメッシュと、記録のない出力先（前の版で作った段）は、細かくしていないものとして比べる。すべての段に記録がないときは一致とみなし、ほかの条件で判断する。

主な原因
    一部の段でだけ、翼端を細かくしたメッシュが品質の条件を満たさなかったか、gmsh が異常終了した（:ref:`IY-F516 <IY-F516>` がその段の計算で出ている）。

対処
    すべての段の ``wall_size`` を同じ値に少し変えて作り直すか、細かくしなかった段の ``size_factor`` を少し変えて作り直すと、gmsh の結果が変わってメッシュができることがある。``wall_size`` は段の設定のハッシュ（G2）に入るので、一部の段だけ変えると段の差に ``size_factor`` 以外の違いが混ざる。そろわないときは、すべての段を ``tip_refinement = false`` で作り直して比べる。

関連
    :ref:`sec-cfd-gci`、:ref:`sec-cfd-tip-edges`

.. _IY-F548:

IY-F548
-------

重大度: ワーニング

メッセージ::

    warning[IY-F548]: the base drag of the table is the CFD base force (<cause>), "CFD base: unqualified cross-check": a single run does not evaluate the grid and closure sensitivity of the base force (grid_sensitivity and closure_sensitivity are not evaluated at any Mach number); M <Mach>: <gate> fails, <gate> not evaluated, ...; the model base (rans_base = "model", the default) is the base drag the flight model is built on

意味
    RANS の係数表の底面抗力が、RANS が底面に積分した力である。``<cause>`` はその理由で、``rans_base = "cfd"`` か、履歴に部品ごとの ``CFx`` の列がなく、軸力が底面を含む全体の力になったこと（一部のケースだけなら :ref:`IY-F505`、すべてのケースなら :ref:`IY-F506`。設定が ``"model"`` でも底面は CFD の値になる）である。表の底面抗力は RANS が底面に積分した力で、適格性を確認していない相互比較の値のラベル（``CFD base: unqualified cross-check``）が付く（:ref:`sec-cfd-base-check`）。1 回の計算では、近い後流のメッシュとの関係（``grid_sensitivity``）も乱流モデルとの関係（``closure_sensitivity``）も確かめられないので、どの Mach 数でもこの二つは確かめていない。メッセージは、それに加えて、1 回の計算で確かめる条件（迎角 0 のケースの収束、近い後流の細分化、公表された底面圧力の帯）を満たさない、または確かめられない Mach 数を挙げる。係数表の記録と ``cfd_report.json`` の ``base_crosscheck`` に、Mach 数ごとの条件と、モデルの底面抗力との差がある。

主な原因
    CFD の底面の力を係数表の底面抗力に選んだ。または、SU2 の履歴に部品ごとの ``CFx`` の列がなかった。

対処
    列がないときは :ref:`IY-F505` の対処（:ref:`IY-F506` も同じ）で列を出して作り直す。相互比較の値として見るだけなら ``rans_base`` を消し（既定の ``"model"``\ ）、CFD の底面の力は記録の相互比較の値で見る。CFD の底面の力で表を作るときは、``wake_refinement = true`` で近い後流を細かくし、迎角 0 のケースを収束させる。それでもラベルは変わらない。

関連
    :ref:`sec-cfd-base-check`、:ref:`sec-cfd-wake-box`、:ref:`IY-O553 <IY-O553>`

.. _IY-F549:

IY-F549
-------

重大度: ワーニング

メッセージ::

    warning[IY-F549]: the near wake of the meshes is refined on some levels and not on others (M <Mach>: <level> wake refined, <level> wake not refined, ...): the levels are different meshes, not one mesh refined by size_factor

意味
    ``cfd-gci`` で、ある Mach 数のメッシュの近い後流（:ref:`sec-cfd-wake-box`）が、細かくした段と細かくしなかった段に分かれている。段の差に ``size_factor`` 以外の違いが混ざるので、その Mach 数の量では同じ問題の条件（G2）を満たさないものとし、その 3 段の格子収束指標は求めない（終了ステータスは :ref:`IY-O048 <IY-O048>` の 3）。底面の平面がないために細かくしなかったメッシュと、記録のない出力先（前の版で作った段）は、細かくしていないものとして比べる。すべての段に記録がないときは一致とみなし、ほかの条件で判断する。

主な原因
    段によって ``wake_refinement`` の設定が違う。

対処
    すべての段を同じ ``wake_refinement`` で作り直す。

関連
    :ref:`sec-cfd-gci`、:ref:`sec-cfd-wake-box`

.. _IY-F551:

IY-F551
-------

重大度: ワーニング

メッセージ::

    warning[IY-F551]: the warm start diverged (<reason>); solved again from the same restart with the CFL of the SA equation at 0.2 of the flow CFL

意味
    RANS のケースで、隣のケースの解から始めた暖機起動が発散して止められたので、同じ解から、乱流量（SA の方程式）の CFL 数だけを流れの CFL 数の 0.2 倍にして、一度だけ解き直した。流れの CFL 数の上限、フラックス、再構成、制限関数は最初の試行と同じである。``<reason>`` は、発散を止めた規則が挙げる理由である。解き直しは、ほかの暖機起動と同じ規則で判定される。
    解き直しも発散したときは、一様流から解き直す（:ref:`IY-F525 <IY-F525>`）。停滞した冷えた始めのケースの解き直し（:ref:`IY-F535 <IY-F535>`）では、解き直しを諦めて冷えた始めの結果のままにする（:ref:`IY-F536 <IY-F536>`）。

主な原因
    暖機元の解が、このケースの条件に合わなかった。

対処
    対応は不要である。

関連
    :ref:`sec-cfd-int-rans-stages`、:ref:`IY-F525 <IY-F525>`、:ref:`IY-F536 <IY-F536>`

