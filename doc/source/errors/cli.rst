.. _errors-cli:

コマンドと出力のエラーとワーニング
==================================

コマンドの引数、出力ディレクトリ、飛行・分散計算の警告と結果の使用可否が出力するエラーとワーニングの一覧である。エラーは ``error[IY-Onnn]: …``、ワーニングは ``warning[IY-Onnn]: …`` の形で表示する（クワイエットモードではワーニングも同じ形で標準エラーへ出す）。終了コード 3 の結果は ``ignisyeet: RESULTS NOT USABLE: [IY-Onnn] …`` または ``ignisyeet: INCOMPLETE RESULTS: [IY-Onnn] …`` の形で表示する。ワーニングの文字列は ``[IY-Onnn]`` を先頭に付けたまま ``summary.json`` などの ``warnings`` 配列にも書く。山括弧 ``<…>`` は実行時の値に置き換わる箇所である。

.. _IY-O001:

IY-O001
-------

重大度: エラー

メッセージ::

    error[IY-O001]: --descent parachute needs recovery.enabled = true

意味
    ``--descent parachute`` を指定したが回収装置が無効である。

主な原因
    ``recovery.enabled = false`` のまま ``sim --descent parachute`` を実行した。

対処
    ``[recovery]`` を有効にするか、``--descent ballistic`` を使う。

.. _IY-O002:

IY-O002
-------

重大度: エラー

メッセージ::

    error[IY-O002]: --aero-table cannot be used with aero.method = "table": the table is aero.table

意味
    ``--aero-table`` を ``aero.method = "table"`` と同時に使った。

主な原因
    外部表（``aero.table``）を使う設定で別の表を指定した。

対処
    ``--aero-table`` を外す。

.. _IY-O003:

IY-O003
-------

重大度: エラー

メッセージ::

    error[IY-O003]: --aero-table and --force cannot be used together

意味
    ``--aero-table`` と ``--force`` を同時に使った。

主な原因
    再利用する表を作り直すよう求めた。

対処
    どちらかを外す。

.. _IY-O004:

IY-O004
-------

重大度: エラー

メッセージ::

    error[IY-O004]: --aero-table: <value> was built for another rocket or other aero settings (cache key <value> vs <hash> of this configuration); 

意味
    ``--aero-table`` の表が、この設定の機体と空力設定で作られたものではない。

主な原因
    形状や空力の設定を変えた後に古い表を指定した。別の計算機で作った表は、形状の数値の最後の桁（有効数字 12 桁より下）が違っても同じ表として受け付ける。それより上の桁が違うときは、別の形状の表である。

対処
    ``ignisyeet aero`` でこの設定の表を作るか、``--aero-table`` を外す。

.. _IY-O005:

IY-O005
-------

重大度: エラー

メッセージ::

    error[IY-O005]: body length <length> m is outside the plausible <value>-<value> m range: check the STL units and rocket.stl_scale (now <value>; 0.001 converts millimetres to metres)

意味
    機体の全長が機体として妥当な範囲（0.1 から 20 m）にない。

主な原因
    ``rocket.stl_scale`` の誤り（mm の STL に 1 を指定した等）。

対処
    ``rocket.stl_scale`` を確認する（mm から m は 0.001）。

関連
    :ref:`page-theory-geometry`

.. _IY-O006:

IY-O006
-------

重大度: エラー

メッセージ::

    error[IY-O006]: rocket.cg_dry = <cg> m is outside the body: it is measured aft of the nose tip and the body is <length> m long (check rocket.stl_scale and the unit of cg_dry)

意味
    ``rocket.cg_dry`` が機体の外にある。

主な原因
    ``rocket.cg_dry`` の単位や基準点の誤り（基準は機首先端、後ろ向きに正）。

対処
    ``rocket.cg_dry`` と ``rocket.stl_scale`` を確認する。

.. _IY-O007:

IY-O007
-------

重大度: エラー

メッセージ::

    error[IY-O007]: the motor (<motor_length> m) is longer than the body (<length> m): check motor.eng (the motor length in its header, in millimetres) and rocket.stl_scale

意味
    モーターが機体より長い。

主な原因
    ``.eng`` の長さの単位（mm）の誤り、``rocket.stl_scale`` の誤り。

対処
    ``motor.eng`` の長さと ``rocket.stl_scale`` を確認する。

.. _IY-O008:

IY-O008
-------

重大度: エラー

メッセージ::

    error[IY-O008]: <value> puts the motor outside the body: the motor is <motor_length> m long and the body <length> m, so motor.aft_x (the motor's aft end, measured aft of the nose tip) must be between <motor_length> and <length> m

意味
    モーターが機体の外に出る位置にある。

主な原因
    ``motor.aft_x`` の誤り。

対処
    ``motor.aft_x`` をモーター長以上、機体長以下にする。

.. _IY-O009:

IY-O009
-------

重大度: エラー

メッセージ::

    error[IY-O009]: CFD tools are missing

意味
    CFD ツールが見つからない（``cfd-check``）。

主な原因
    SU2、MPI、gmsh のいずれかが入っていない。

対処
    ``install.sh --cfd`` でインストールする。直前に表示した ``IY-F`` のメッセージも参照する。

関連
    :ref:`page-theory-cfd-choose`

.. _IY-O011:

IY-O011
-------

重大度: エラー

メッセージ::

    error[IY-O011]: all <errored> wind-grid cases failed with an error (first: <value>); the results are in <value>

意味
    風速グリッドの全ケースがエラーで失敗した。

主な原因
    設定や空力表の不備で全ケースの積分が失敗する。

対処
    メッセージ内の最初のエラーを確認する。結果の CSV にケースごとのエラーが残る。

関連
    :ref:`sec-wind-grid-failed`

.. _IY-O012:

IY-O012
-------

重大度: エラー

メッセージ::

    error[IY-O012]: aero.table is required when aero.method = "table"

意味
    ``aero.method = "table"`` なのに ``aero.table`` がない。

主な原因
    表のパスを書き忘れた。

対処
    ``aero.table`` に外部表のパスを書く。

.. _IY-O013:

IY-O013
-------

重大度: エラー

メッセージ::

    error[IY-O013]: cannot read motor file <value>

意味
    モーターファイル（``motor.eng``）を読めない。

主な原因
    パスの誤り、読み取り権限がない。

対処
    ``motor.eng`` のパスと権限を確認する。

.. _IY-O014:

IY-O014
-------

重大度: エラー

メッセージ::

    error[IY-O014]: cannot read the CAD file <value>

意味
    CAD ファイルを読めず、係数表がこの設定で作られたものかを確かめられない。

主な原因
    ``aero.cfd`` で指定した CAD ファイルがない。

対処
    パスと権限を確認する。

.. _IY-O016:

IY-O016
-------

重大度: エラー

メッセージ::

    error[IY-O016]: cannot copy <value> to <value>

意味
    空力表と付随ファイルを出力ディレクトリへ複写できない。

主な原因
    出力先に書けない、容量が足りない。

対処
    出力先の権限と空き容量を確認する。

.. _IY-O020:

IY-O020
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O020] the rocket is statically UNSTABLE (min static margin <m> cal<value>) (exit status 3)

意味
    機体が静的に不安定で、結果を使えない（終了コード 3）。

主な原因
    圧力中心が重心より前にある。

対処
    重心を前へ寄せるか、フィンを大きくする。

関連
    :ref:`page-howto-keepout-zone`

.. _IY-O021:

IY-O021
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O021] static stability could not be evaluated (<why>) (exit status 3)

意味
    静的安定性を評価できず、結果を使えない（終了コード 3）。

主な原因
    空力表の横力係数が 0 など、静的余裕を計算できない。

対処
    括弧内の理由に従って空力表を確認する。

関連
    :ref:`page-howto-keepout-zone`

.. _IY-O022:

IY-O022
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O022] <value> of <value> lookups beyond the aero table's Mach range (max Mach <value> > mach_max <mach_max>): coefficients are held at the edge; build the table up to at least Mach <need> (exit status 3)

意味
    空力表のマッハ数の上限を超える参照があり、結果を使えない（終了コード 3）。

主な原因
    表の ``aero.mach_max`` が飛行の最大マッハ数より小さい。

対処
    メッセージが示すマッハ数まで表を作る。

関連
    :ref:`page-theory-aero-tables`

.. _IY-O023:

IY-O023
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O023] <value> of <value> lookups below the aero table's Mach range (first Mach <mach_min>): coefficients are held at the edge; build the table down to Mach 0 (exit status 3)

意味
    空力表のマッハ数の下限を下回る参照があり、結果を使えない（終了コード 3）。

主な原因
    表が 0 から始まっていない。

対処
    表をマッハ 0 から作る。

.. _IY-O024:

IY-O024
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O024] <value> of <value> lookups beyond the aero table's angle range (max |alpha| <value> deg > alpha_max <alpha_max> deg): the descent uses extrapolated coefficients; <fix> (exit status 3)

意味
    空力表の迎角の範囲を超える参照があり、結果を使えない（終了コード 3）。

主な原因
    降下中の迎角が表の最大迎角より大きい。

対処
    表を迎角 90 度（一般表は 180 度）まで作る。

関連
    :ref:`page-theory-aero-tables`

.. _IY-O025:

IY-O025
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O025] <value>: <hint><more> (exit status 3)

意味
    分散計算に静的に不安定なサンプルがあり、結果を使えない（終了コード 3）。

主な原因
    摂動で静的余裕が負になる。

対処
    静的余裕を増やすか、重心と空力のシグマを小さくする。

関連
    :ref:`sec-dispersion-unstable`

.. _IY-O026:

IY-O026
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O026] <value> (exit status 3)

意味
    分散計算に静的安定性を評価できないサンプルがあり、結果を使えない（終了コード 3）。

主な原因
    空力表から静的余裕を計算できない。

対処
    括弧内の理由に従って空力表を確認する。

関連
    :ref:`sec-dispersion-unstable`

.. _IY-O027:

IY-O027
-------

重大度: エラー

メッセージ::

    ignisyeet: INCOMPLETE RESULTS: [IY-O027] the flight did not land within sim.max_time = <value> s (exit status 3)

意味
    飛行が ``sim.max_time`` までに着地しなかった（終了コード 3）。

主な原因
    降下が遅い、開傘しなかった。

対処
    ``sim.max_time`` を延ばすか降下条件を確認する。

.. _IY-O028:

IY-O028
-------

重大度: エラー

メッセージ::

    ignisyeet: INCOMPLETE RESULTS: [IY-O028] <failed> of <value> wind-grid cases did not land (exit status 3)

意味
    風速グリッドに着地しなかったケースがある（終了コード 3）。

主な原因
    降下が遅い、``sim.max_time`` が短い。

対処
    ``sim.max_time`` と降下条件を確認する。

関連
    :ref:`sec-wind-grid-failed`

.. _IY-O029:

IY-O029
-------

重大度: エラー

メッセージ::

    ignisyeet: INCOMPLETE RESULTS: [IY-O029] <failed> Monte Carlo runs did not land or failed; the statistics are incomplete (exit status 3)

意味
    モンテカルロに着地しなかった、または失敗したサンプルがある（終了コード 3）。

主な原因
    降下が遅い、摂動で失敗した。

対処
    ``dispersion_mc.csv`` の status を確認する。

関連
    :ref:`sec-mc-failure`

.. _IY-O030:

IY-O030
-------

重大度: エラー

メッセージ::

    error[IY-O030]: cannot create <value>

意味
    出力ディレクトリを作れない。

主な原因
    親ディレクトリがない、権限がない、同名のファイルがある。

対処
    ``output.dir`` または ``--out`` を確認する。

.. _IY-O031:

IY-O031
-------

重大度: エラー

メッセージ::

    error[IY-O031]: another ignisyeet run is using <0> (lock file <0>/.ignisyeet.lock, pid 1); wait for it or use a different --out (if no other run is active, delete <0>/.ignisyeet.lock)

意味
    別の ignisyeet がこの出力ディレクトリを使っている。

主な原因
    同じ出力先で複数のコマンドを同時に実行した。ロックファイルが残っている。

対処
    実行中のコマンドが終わるまで待つか、``--out`` で別のディレクトリを使う。他に実行中のものがなければロックファイルを削除する。

関連
    :ref:`sec-output-lock`

.. _IY-O032:

IY-O032
-------

重大度: エラー

メッセージ::

    error[IY-O032]: cannot create the lock file <value>

意味
    ロックファイルを作れない。

主な原因
    出力先に書き込めない。

対処
    出力先の権限を確認する。

.. _IY-O033:

IY-O033
-------

重大度: エラー

メッセージ::

    error[IY-O033]: cannot write <value>

意味
    ファイルを書き込めない。

主な原因
    出力先に書けない、容量が足りない。

対処
    出力先の権限と空き容量を確認する。

.. _IY-O034:

IY-O034
-------

重大度: エラー

メッセージ::

    ignisyeet: RESULTS NOT USABLE: [IY-O034] <n> of <total> aero lookups used table nodes that depend on CFD cases that did not converge (<classes>; Mach <lo> to <hi>, |alpha| up to <a> deg): ... (exit status 3)

意味
    飛行（分散計算では全ての実行）が、収束していない CFD ケースに依存する空力表のノードを、空力が効く引き出しで使った（終了コード 3）。収束していないケースの係数には、表が評価しない反復誤差が含まれる。収束しているケースは、履歴の分類が ``converged`` で、RANS のケースでは受け入れの判定も収束（``cfd_cases.csv`` の ``rans_verdict`` が ``converged``）のケースである。停滞、振動、受け入れ（未収束）の判定で受け入れた RANS のケースは、分類が ``converged`` でも収束していないケースである。Euler のケースは分類で決まり、早期終了して ``status`` が ``accepted`` のケースも、分類が ``converged`` なら収束しているケースである（:ref:`sec-aero-quality`）。メッセージの括弧内は、参照が使った最も収束の悪いケースの状態ごとの参照数（``unfinished``、``stalled``、``limit_cycle``、``diverged``）と、その参照のマッハ数と迎角の範囲、動圧の最大値（飛行の最大動圧に対する比）である。動圧が最大の 5 % に満たない引き出しだけが使ったときは、この終了条件にならない。収束の判定が付かない ``unknown`` のケースは、この終了条件ではなく :ref:`IY-O552` のワーニングになる。結果が得られずに失敗し、履歴が ``diverged`` などと分類されたケースに依存するノードも、この終了条件に入る。そのときは、参照の最も悪い状態が失敗したケースのノードから来ているものの数と範囲が、メッセージの末尾に付く（収束していない計算済みのケースのノードのほうが悪い状態の参照は、この数に入らない）。

主な原因
    表の元になった CFD ケースの一部が反復の上限や打ち切りで収束していないか、残差が停滞したまま、または係数が振動したまま受け入れられた。あるいは、一部のケースが失敗し（SU2 のエラー、履歴の発散、出力ファイルの欠けなど）、表がその値を周りのケースから補っている。ノードは、ケースの値の変化に対して自分の値が 1 % 以上の割合で変わるすべてのケースに依存する。迎角 0 での傾きを決める 2 つの小さい迎角のケースや、補間で隣り合うケースを含むので、収束していないケースの影響は、それを囲むセルの外のノードにも及ぶ。

対処
    ``cfd_cases.csv`` の ``convergence`` と ``rans_verdict``\ （``convergence`` が ``converged`` でないケースと、``rans_verdict`` が ``converged`` でない RANS のケースが収束していない）と、``cfd_report.json`` の ``unconverged_cases`` で、収束していないケースのマッハ数と迎角を確認する。反復数を増やす、メッシュを見直すなどでそのケースを収束させて表を作り直すか、飛行がそのケースの近くを通らないようにする。失敗したケースは、ケースのディレクトリの ``failed.json`` に理由があり、``cfd_cases.csv`` では ``status`` が ``failed`` の行である。原因を直して ``ignisyeet aero --force`` を実行すると、そのケースが解き直される（設定を変えずに直したときに ``--force`` を付けないと、前の表がそのまま使われる）。
    反復数（``iterations``）やメッシュの設定を変えて直したときは、表は ``--force`` なしで作り直されるが、ケースの SU2 の設定やメッシュも変わるので、そのケースだけでなく、変わったケースがすべて（反復数なら全ケースが）解き直される。

関連
    :ref:`IY-O550`、:ref:`IY-F528`、:ref:`sec-aero-quality`

.. _IY-O040:

IY-O040
-------

重大度: エラー

メッセージ::

    error[IY-O040]: expected 'ballistic' or 'parachute'

意味
    ``--descent`` の値が ``ballistic`` でも ``parachute`` でもない。

主な原因
    綴りの誤り。

対処
    ``ballistic`` か ``parachute`` を指定する。

.. _IY-O041:

IY-O041
-------

重大度: エラー

メッセージ::

    error[IY-O041]: the output directory <value> does not exist; run sim, dispersion or aero first (or give the directory of the run with --out)

意味
    ``report`` が結果を読む出力ディレクトリがない。

主な原因
    ``sim``、``dispersion``、``aero`` をまだ実行していない。実行時に ``--out`` で別のディレクトリへ書いたのに、``report`` に同じ ``--out`` を渡していない。``output.dir`` の綴りの誤り。

対処
    先に結果を作る。``--out`` を付けて実行したときは、``report`` にも同じ ``--out`` を付ける。

関連
    :ref:`sec-cli-report`

.. _IY-O042:

IY-O042
-------

重大度: エラー

メッセージ::

    error[IY-O042]: no result files in <value> (looked for summary.json, dispersion.csv, dispersion_mc.csv, dispersion_summary.json, aero_table.json, geometry.json); run geom, aero, sim or dispersion first

意味
    ``report`` が読む出力ディレクトリに、結果のファイルが 1 つもない。

主な原因
    ディレクトリは作られているが、まだどのコマンドも結果を書いていない。別のプログラムのディレクトリを指している。

対処
    ``geom``、``aero``、``sim``、``dispersion`` のどれかを実行してから、``report`` を実行する。

関連
    :ref:`sec-cli-report`

.. _IY-O043:

IY-O043
-------

重大度: エラー

メッセージ::

    error[IY-O043]: cannot read <value>: not valid JSON

意味
    ``report`` が結果のファイルを読めない、または JSON として解釈できない。

主な原因
    ファイルの読み取り権限がない。書き込みの途中で止まって欠けている。手で編集して JSON が壊れた。

対処
    該当のコマンド（``sim`` なら ``summary.json``、``dispersion`` なら ``dispersion_meta.json`` と ``dispersion_summary.json``、``aero`` なら ``aero_table.json``）を実行し直して、ファイルを作り直す。

関連
    :ref:`sec-cli-report`

.. _IY-O044:

IY-O044
-------

重大度: エラー

メッセージ::

    error[IY-O044]: cfd-gci: cannot read <DIR>/cfd_cases.csv: is it the output directory of a finished `ignisyeet aero` CFD run?

意味
    ``cfd-gci`` に渡したディレクトリに、CFD の実行の結果（``cfd_cases.csv`` と ``cfd_report.json``）がない、または読めない。

主な原因
    ディレクトリが CFD の出力先ではない。``aero.method`` が ``"cfd"`` でない実行の出力先を指した。実行がまだ終わっていない。

対処
    ``ignisyeet aero`` で ``aero.method = "cfd"`` の実行を終えた出力先を渡す。

関連
    :ref:`sec-cfd-gci-run`

.. _IY-O045:

IY-O045
-------

重大度: エラー

メッセージ::

    error[IY-O045]: cfd-gci: <DIR> records no size_factor of the mesh (neither a mesh_stats.json of the mesh directories nor `mesh_stats` or `mach_meshes` of cfd_report.json): the output has no size_factor record; rebuild this level with `ignisyeet aero --force`

意味
    ディレクトリの結果に、メッシュの細かさの倍率（``size_factor``）が記録されていない。段の順序と細かさの比が決まらないので、格子収束指標を求めない。

主な原因
    出力先の ``cfd_report.json`` とメッシュの統計に ``size_factor`` の記録がない。

対処
    この段を ``ignisyeet aero --force`` で作り直す。

関連
    :ref:`sec-cfd-size-factor`

.. _IY-O046:

IY-O046
-------

重大度: エラー

メッセージ::

    error[IY-O046]: cfd-gci: the directory <DIR> is given twice; every level needs its own output directory

意味
    同じディレクトリを 2 回渡した。同じ段を 2 回数えても、別の段にはならない。

主な原因
    コマンドのディレクトリの書き間違い。

対処
    段ごとの出力先を一つずつ渡す。

関連
    :ref:`sec-cfd-gci-run`

.. _IY-O047:

IY-O047
-------

重大度: エラー

メッセージ::

    error[IY-O047]: cfd-gci: <file> has no column `<name>`

意味
    ``cfd_cases.csv`` または ``cfd_report.json`` を読めない。列がない、行の欄の数が見出しと合わない、数値が読めない、JSON として正しくない、のいずれかである。

主な原因
    ファイルが途中で切れている、手で編集された、または別の形式である。

対処
    その段を ``ignisyeet aero --force`` で作り直す。

関連
    :ref:`sec-cfd-gci-run`

.. _IY-O048:

IY-O048
-------

重大度: エラー

メッセージ::

    ignisyeet: INCOMPLETE RESULTS: [IY-O048] cfd-gci: the GCI of <n> of <N> quantities was not computed (<k> computed); the gate that failed is in the result column, the numbers are in the CSV and JSON (exit status 3)
    ignisyeet: INCOMPLETE RESULTS: [IY-O048] cfd-gci: <n> of <N> quantities have neither a GCI nor a least-squares uncertainty (<k> GCI computed, <m> least-squares computed); the gate that failed is in the result columns, the numbers are in the CSV and JSON (exit status 3)

意味
    不確かさを求められない量がある（終了コード 3）。3 段のときは、最も細かい 3 段の格子収束指標を求められない量があり、1 つ目の形で出る。4 段以上のときは、格子収束指標も最小二乗の不確かさ（:ref:`sec-cfd-gci-ls`）も求められない量があり、2 つ目の形で出る。適用条件（格子収束指標は G1 から G7、最小二乗の不確かさは G1 から G4）のどれかが満たされなかったか、確かめるための情報が出力先になかった。表の ``result`` の欄に、量ごとに、満たされなかった条件が出る。段が 3 つに満たないときは ``no GCI was computed: …`` の形で、その理由が出る。

主な原因
    ケースが収束していない。反復の不確かさが差に比べて大きい。差が単調に小さくならない。観測された次数が 0.25 未満か 10 を超える。メッシュが相似でない。

対処
    ``result`` の欄の条件を読む。それぞれの意味と対処は :ref:`sec-cfd-gci` の表にある。求められない量は、段を変えるか反復を増やして作り直す。

関連
    :ref:`sec-cfd-gci`

.. _IY-O060:

IY-O060
-------

重大度: エラー

メッセージ::

    error[IY-O060]: cfd-uncertainty: cannot read <path> (the --json output of `ignisyeet cfd-gci`)

    error[IY-O060]: cfd-uncertainty: <path> is not valid JSON

    error[IY-O060]: cfd-uncertainty: the input has no `results` list: it is not the --json output of `ignisyeet cfd-gci`

意味
    ``cfd-uncertainty`` の入力を読めないか、``cfd-gci`` が ``--json`` に書いたファイルではない。

主な原因
    ファイルのパスの誤り。``--out`` の CSV を渡した。別のコマンドの JSON を渡した。

対処
    ``ignisyeet cfd-gci <dir> <dir> <dir> --json FILE`` で書いた JSON を渡す。

関連
    :ref:`sec-cfd-uncertainty`

.. _IY-O061:

IY-O061
-------

重大度: エラー

メッセージ::

    ignisyeet: INCOMPLETE RESULTS: [IY-O061] cfd-uncertainty: <n> of <N> Mach numbers have no row (a family was not computed there); the standard deviations between the rows are interpolated and beyond them held (exit status 3)

    ignisyeet: INCOMPLETE RESULTS: [IY-O061] cfd-uncertainty: no Mach number has all of cn_rel, ca_rel and xcp_abs computed (<n> of <N> without a row), so <path> was not written (exit status 3)

意味
    不確かさの表の三つの列（``cn_rel``、``ca_rel``、``xcp_abs``）がすべて求まらなかったマッハ数がある（終了コード 3）。そのマッハ数は表に行を持たない。どのマッハ数でも求まらなかったときは、ファイルを書かない（すでにあるファイルはそのまま残る）。

主な原因
    3 段の GCI も最小二乗の不確かさも求められない量がある。たとえば ``cna``、``ca_cfd``、``xcp`` の収束の条件（G4）や漸近範囲（G7）が満たされず、段が 3 つしかなくて最小二乗の不確かさがない。

対処
    画面に出るマッハ数ごとの理由（どの列の、どの量が、どの条件で求まらなかったか）を読み、``cfd-gci`` の結果を直す（:ref:`IY-O048`）。値を作り直せないときは、行を手で書き足す。表にないマッハ数の標準偏差は、近い行の値から補間され、端の外では端の値になる。

関連
    :ref:`sec-cfd-uncertainty`

.. _IY-O062:

IY-O062
-------

重大度: エラー

メッセージ::

    error[IY-O062]: dispersion.monte_carlo.aero_uncertainty = "table" needs the uncertainty table, but <path> does not exist (it is read from beside the aero table or from dispersion.monte_carlo.aero_uncertainty_file; write it by hand or with `ignisyeet cfd-uncertainty`)

意味
    ``aero_uncertainty = "table"`` のモンテカルロ解析で、不確かさの表のファイルがない。計算を始める前に止まる。

主な原因
    ``aero_uncertainty.csv`` を係数表のディレクトリに置いていない。``aero_uncertainty_file`` のパスが違う。出力先を変えたあとで、表を前の出力先に置いたままにした。

対処
    メッセージのパスにファイルを置くか、``aero_uncertainty_file`` で場所を指定する。表がなければ手で書くか、``ignisyeet cfd-uncertainty`` で作る。

関連
    :ref:`sec-aero-uncertainty-file`

.. _IY-O500:

IY-O500
-------

重大度: ワーニング

メッセージ::

    warning[IY-O500]: <key> = <step> is coarse (> <COARSE_MACH_STEP>): the coefficients are interpolated linearly between the Mach rows, which smooths over the transonic drag rise and shifts the apogee (0.02 is typical)

意味
    空力表のマッハ刻みが粗い（0.1 超）。
    ``aero``、``sim``、``dispersion`` で表示する。外部の係数表（``method = "table"``）は、表そのものの格子なので対象外である。

主な原因
    ``aero.mach_step`` または ``aero.general_mach_step`` が大きい。

対処
    0.02 程度にする。遷音速の抗力上昇がなまり、頂点高度がずれる。

関連
    :ref:`page-theory-aero-tables`

.. _IY-O501:

IY-O501
-------

重大度: ワーニング

メッセージ::

    warning[IY-O501]: aero.alpha_step_deg = <value> is coarse (> <COARSE_ALPHA_STEP_DEG> deg): the normal force and centre of pressure are interpolated linearly between the rows (1 deg is typical)

意味
    空力表の迎角刻みが粗い（5 度超）。
    ``aero``、``sim``、``dispersion`` で表示する。外部の係数表（``method = "table"``）は対象外である。

主な原因
    ``aero.alpha_step_deg`` が大きい。

対処
    1 度程度にする。

.. _IY-O502:

IY-O502
-------

重大度: ワーニング

メッセージ::

    warning[IY-O502]: body length <length> m is outside the plausible <value>-<value> m range: check rocket.stl_scale (now <value>; 0.001 converts millimetres to metres)

意味
    機体の全長が妥当な範囲（0.1 から 20 m）にない。
    ``method = "table"`` の外部の表では、表の ``length`` について同じ範囲を検査する。STL から作る機体では、範囲外はエラーである（:ref:`IY-O005`）。

主な原因
    ``rocket.stl_scale`` の誤り。

対処
    ``rocket.stl_scale`` を確認する。

.. _IY-O503:

IY-O503
-------

重大度: ワーニング

メッセージ::

    warning[IY-O503]: body diameter <diameter> m is outside the plausible <value>-<value> m range: check rocket.stl_scale (now <value>)

意味
    機体の直径が妥当な範囲（0.005 から 3 m）にない。
    ``geom`` でも表示する。``method = "table"`` の外部の表では、表の ``ref_diameter`` について同じ範囲を検査する。mm 単位の STL なら ``rocket.stl_scale`` は ``0.001`` である。

主な原因
    ``rocket.stl_scale`` の誤り。

対処
    ``rocket.stl_scale`` を確認する。

.. _IY-O504:

IY-O504
-------

重大度: ワーニング

メッセージ::

    warning[IY-O504]: THE FLIGHT DID NOT LAND within sim.max_time = <value> s: there is no landing point; raise sim.max_time or check the descent (parachute, drag area, launch angle)

意味
    飛行が ``sim.max_time`` までに着地せず、着地点がない。

主な原因
    降下が遅い、開傘しなかった。

対処
    ``sim.max_time`` を延ばすか降下条件を確認する。

.. _IY-O505:

IY-O505
-------

重大度: ワーニング

メッセージ::

    warning[IY-O505]: static stability could not be evaluated (<why>): the results are not usable until it is

意味
    静的安定性を評価できていない。

主な原因
    空力表から静的余裕を計算できない。

対処
    括弧内の理由に従う。評価できるまで結果は使えない。

.. _IY-O506:

IY-O506
-------

重大度: ワーニング

メッセージ::

    warning[IY-O506]: static margin <value> cal<at> is negative: the centre of pressure is forward of the CG, the rocket is UNSTABLE

意味
    静的余裕が負で、機体が不安定である。
    判定に使う静安定余裕は、自由飛行中の最小値とランチャ離脱時の値の小さいほうである。自由飛行中の最小値は、ランチャ離脱の時刻から頂点までのうち対気速度が 10 m/s を超える間に、積分のステップの始端ごとに測った値で、離脱時の対気速度が 10 m/s を超えればランチャ離脱の時刻の値を含む。ランチャ離脱時の値は対気速度によらず求める。迎角 0 の極限の小迎角の余裕である（:ref:`sec-static-margin-general`）。最小の余裕をとった時刻と Mach 数を添える。

主な原因
    圧力中心が重心より前にある。

対処
    重心を前へ寄せるか、フィンを大きくする。

関連
    :ref:`page-howto-keepout-zone`

.. _IY-O507:

IY-O507
-------

重大度: ワーニング

メッセージ::

    warning[IY-O507]: minimum static margin <value> cal<at> is below 1.0 cal: low static margin

意味
    最小の静的余裕が 1.0 cal 未満である。
    最小の静安定余裕が 0 cal 以上 1.0 cal 未満の場合である。不安定とは呼ばない。

主な原因
    重心が後ろ、フィンが小さい。

対処
    静的余裕を 1.5 cal 以上にする。

関連
    :ref:`page-howto-keepout-zone`

.. _IY-O508:

IY-O508
-------

重大度: ワーニング

メッセージ::

    warning[IY-O508]: minimum static margin <value> cal<at> is below the recommended 1.5 cal (marginal)

意味
    最小の静的余裕が推奨の 1.5 cal 未満である。
    最小の静安定余裕が 1.0 cal 以上 1.5 cal 未満の場合である。

主な原因
    同上。

対処
    静的余裕を増やす。

.. _IY-O509:

IY-O509
-------

重大度: ワーニング

メッセージ::

    warning[IY-O509]: the ballistic descent fell broadside (angle of attack 60 to 120 deg for <value> s): the landing depends on the large-angle aerodynamics, which are not validated

意味
    弾道降下が横向き（迎角 60 から 120 度）で落ちた。
    頂点のあとの弾道落下で、全迎角が 60° から 120° の間で 10 s を超えて飛んだときに出る。結果を使えないものとはせず、終了ステータスは変えない。

主な原因
    降下中の姿勢が安定しない。

対処
    着地点は大迎角の空力に依存し、その空力は検証していない。降下方式を見直す。

関連
    :ref:`sec-dispersion-broadside`

.. _IY-O510:

IY-O510
-------

重大度: ワーニング

メッセージ::

    warning[IY-O510]: roll resonance: the roll rate crosses the resonance rate of the pitch oscillation (<value> rad/s) at t = <value> s, Mach <value><value>; the lateral CG offset, thrust misalignment or asymmetric aero moment can amplify the angle of attack there

意味
    ロール角速度がピッチ振動の共振角速度と交差する。
    トリムの強制（乾燥重心の横ずれ、推力線の傾きかオフセット、迎角 0 のモーメントを持つ一般表）がある飛翔（``sim`` と、``dispersion`` の公称の飛翔）で、上昇中にロール角速度が共振のロール角速度を横切ったときに出る。2 回以上横切ったときは ``(2 crossings)`` の形で回数を添える。対称なカントはロールを起こすだけで、トリムの強制ではない。結果パネルにも ``roll resonance`` の行が出る。終了ステータスは変えない（:ref:`sec-roll-resonance`）。

主な原因
    ロール率の上昇がピッチ固有振動数を通過する。

対処
    重心の横ずれ、推力の傾き、非対称なモーメントが迎角を増幅する可能性がある。

.. _IY-O511:

IY-O511
-------

重大度: ワーニング

メッセージ::

    warning[IY-O511]: recovery.main_altitude = <m> m is above the apogee (<value> m): the main opens together with the drogue

意味
    ``recovery.main_altitude`` が頂点高度以上で、主傘がドローグと同時に開く。

主な原因
    主傘の開傘高度の設定が高すぎる。

対処
    頂点より低い高度にする。

.. _IY-O512:

IY-O512
-------

重大度: ワーニング

メッセージ::

    warning[IY-O512]: apogee <value> m is above the top of the wind profile (<top> m): the wind above <top> m is held at the top value

意味
    頂点高度が風プロファイルの最上段より高い。

主な原因
    プロファイルが低い高度までしかない。

対処
    最上段の風が上空でも一定とみなされる。上空までの風を用意する。

関連
    :ref:`sec-wind-profile`

.. _IY-O513:

IY-O513
-------

重大度: ワーニング

メッセージ::

    warning[IY-O513]: the wind profile starts at <bottom> m: the wind below is held at the lowest row

意味
    風プロファイルの最下段が地面より高い。

主な原因
    プロファイルが 0 m の行から始まらない。

対処
    最下段より下の風は最下段の値で一定とみなされる。0 m の行を加える。

.. _IY-O514:

IY-O514
-------

重大度: ワーニング

メッセージ::

    warning[IY-O514]: apogee <value> m is above <WIND_VALID_HEIGHT> m, the validity height of the <value> wind profile: the profile is extrapolated there, and wind.speed = <value> m/s is the speed at wind.ref_height = <value> m, so the winds aloft and the landing point are model-dependent

意味
    頂点高度が風モデルの有効高さ（1000 m）より高い。
    風のモデルが ``power`` または ``log`` で、頂点が地上 1000 m を超え、風速が 0 でないときに出る（``dispersion`` の風の格子では、最大の風速が 0 でないとき）。判定に使う風速は、その飛翔で使う基準風速である（``profile`` では ``wind.speed`` ではなく表から求めた値）。

主な原因
    べき乗則や対数則を高高度まで外挿している。

対処
    上空の風と着地点はモデル依存になる。風プロファイルを使う。

関連
    :ref:`page-theory-wind`

.. _IY-O515:

IY-O515
-------

重大度: ワーニング

メッセージ::

    warning[IY-O515]: rail exit speed <value> m/s is below <MIN_RAIL_EXIT_SPEED> m/s: the fins have little authority at rail exit and the rocket is easily blown off the rail line; use a longer rail or a higher thrust-to-weight ratio

意味
    レール離脱速度が 15 m/s 未満である。

主な原因
    レールが短い、推力重量比が低い。

対処
    レールを長くするか、推力重量比を上げる。

.. _IY-O516:

IY-O516
-------

重大度: ワーニング

メッセージ::

    warning[IY-O516]: the wind angle of attack at rail exit is <value> deg (wind <wind_speed> m/s at <h> m, rail exit speed <v> m/s), above <MAX_RAIL_EXIT_WIND_ALPHA_DEG> deg: the rocket will weathercock strongly off the rail

意味
    レール離脱時の風の迎角が 15 度を超える。
    風速 :math:`W` は、``sim`` では設定の風、``dispersion`` の風の格子では格子の最大の風速、モンテカルロ解析では公称の風速に風速の標準偏差の 2 倍を足した値の風で、離脱の高さ（レール長 × sin 射角）で求める。``profile`` では、表をその平均風速に拡大した風を使う。離脱速度は公称の飛翔の値である。風による迎角は :math:`\arctan(W/v)` である。

主な原因
    横風に対してレール離脱速度が低い。

対処
    レール離脱速度を上げる。

.. _IY-O517:

IY-O517
-------

重大度: ワーニング

メッセージ::

    warning[IY-O517]: the motor still burns at apogee + recovery.delay (t = <value> s, thrust <value> N): the <first> deployment is delayed to burnout at <t> s

意味
    開傘時刻にモーターがまだ燃焼しており、開傘を燃え尽きまで遅らせた。

主な原因
    ``recovery.delay`` が短い。

対処
    ``recovery.delay`` を延ばす。

.. _IY-O518:

IY-O518
-------

重大度: ワーニング

メッセージ::

    warning[IY-O518]: the <what> opens at <value> m/s (q = <value> kPa): a canopy is unlikely to survive; the landing point assumes it does - check <key>

意味
    開傘時の速度または動圧が大きく、パラシュートが耐えにくい。
    パラシュート降下の飛翔（``sim`` と、``dispersion`` の公称の飛翔。着地しなかった飛翔も含む）で、開いたときの対気速度が 50 m/s を超えるか、動圧が 2 kPa を超えると出る。二段開傘では ``the parachute`` の代わりに ``the drogue`` と ``the main`` について判定し、メインの文の末尾は ``check recovery.main_altitude`` である。着地点はパラシュートが壊れないものとして計算している。開傘時の対気速度と動圧は ``summary.json`` に残る（:ref:`sec-file-summary`）。

主な原因
    ``recovery.delay`` や ``recovery.main_altitude`` の設定が不適切である。

対処
    メッセージが示す設定を見直す。

.. _IY-O519:

IY-O519
-------

重大度: ワーニング

メッセージ::

    warning[IY-O519]: parachute descent landed at <value> m/s: the parachute did not deploy before landing (recovery.delay = <value> s)

意味
    パラシュートが着地までに開かなかった。

主な原因
    ``recovery.delay`` が長すぎる。

対処
    ``recovery.delay`` を短くする。

.. _IY-O520:

IY-O520
-------

重大度: ワーニング

メッセージ::

    warning[IY-O520]: parachute descent landed at <value> m/s, which is above <MAX_PARACHUTE_LANDING_SPEED> m/s: check recovery.cd_s

意味
    パラシュート降下の着地速度が 15 m/s を超える。

主な原因
    ``recovery.cd_s`` が小さい。

対処
    ``recovery.cd_s`` を確認する。

.. _IY-O521:

IY-O521
-------

重大度: ワーニング

メッセージ::

    warning[IY-O521]: wind profile scaled by a factor of <factor> (<what> <v> m/s vs profile mean <value> m/s)<aloft>

意味
    風プロファイルを大きく拡大または縮小して使った。
    拡大率 :math:`k` が 3 を超えるか 1/3 を下回るケースがあるときに出る。最も極端なケースの拡大率と、表の風速の最大値を拡大した値を示す。モンテカルロ解析では ``wind grid`` が ``Monte Carlo sample`` になる。

主な原因
    風速グリッドやモンテカルロの風速がプロファイルの平均風速から大きく離れている。

対処
    上空の風が非現実的な値になっていないか確認する。

関連
    :ref:`sec-wind-scaling`

.. _IY-O522:

IY-O522
-------

重大度: ワーニング

メッセージ::

    warning[IY-O522]: <value> of <value> <what> reach above the top of the wind profile (<top> m), up to <highest> m: the wind above is held at the top value

意味
    飛行の一部が風プロファイルの最上段より上に達した。

主な原因
    プロファイルが低い高度までしかない。

対処
    最上段より上の風は一定とみなされる。

.. _IY-O523:

IY-O523
-------

重大度: ワーニング

メッセージ::

    warning[IY-O523]: dispersion.monte_carlo.magnus_scale = <value> has no effect: the aero table has no Magnus slopes (cnpa = cmpa = 0; no built-in method estimates them, supply them in an external table)

意味
    ``dispersion.monte_carlo.magnus_scale`` が効かない。

主な原因
    空力表にマグヌスの傾きがない。

対処
    外部表にマグヌス項を入れるか、``magnus_scale`` を 0 にする。

.. _IY-O524:

IY-O524
-------

重大度: ワーニング

メッセージ::

    warning[IY-O524]: dispersion.monte_carlo.lag_scale = <value> has no effect: the aero table has no lag sums (lag_l0 = lag_l1 = 0)

意味
    ``dispersion.monte_carlo.lag_scale`` が効かない。

主な原因
    空力表にラグの和がない。

対処
    表にラグ列を入れるか、``lag_scale`` を 0 にする。

.. _IY-O525:

IY-O525
-------

重大度: ワーニング

メッセージ::

    warning[IY-O525]: the external aero table has no lag/Magnus columns: the apparent-mass (lag) sums were filled from the geometry (component build-up); Magnus force and induced roll are 0. If its damping sums hold a measured or CFD Cmq + Cmalphadot (which already contains these terms), write lag_l0 and lag_l1 columns of 0 so they are not counted twice

意味
    外部表にラグ（見かけ質量）とマグヌスの列がなく、形状から補った。

主な原因
    古い列構成の外部表。

対処
    減衰の和に実測や CFD の値が入っているなら、``lag_l0`` と ``lag_l1`` を 0 で書いて二重計上を避ける。

.. _IY-O526:

IY-O526
-------

重大度: ワーニング

メッセージ::

    warning[IY-O526]: the aero table has an induced roll cl4 but no fin_count in its sidecar: the sin(4 phi) form of four fins is assumed

意味
    外部表に誘導ロール ``cl4`` があるが、サイドカーに ``fin_count`` がない。

主な原因
    表のサイドカーに枚数が書かれていない。

対処
    4 枚の sin(4φ) 形を仮定する。サイドカーに ``fin_count`` を書く。

.. _IY-O527:

IY-O527
-------

重大度: ワーニング

メッセージ::

    warning[IY-O527]: the external aero table has no lag/Magnus columns and the geometry is unavailable: the flight has no apparent-mass (lag) terms, Magnus force or induced roll

意味
    外部表にラグ・マグヌスの列がなく、形状も使えないため、これらの項を 0 にした。

主な原因
    形状が読めない外部表。

対処
    形状を用意するか、列を持つ表を使う。

.. _IY-O528:

IY-O528
-------

重大度: ワーニング

メッセージ::

    warning[IY-O528]: the external aero table has no roll terms and the geometry is unavailable (<e>); the rocket will not roll

意味
    外部表にロール項がなく、形状も使えないため、機体はロールしない。

主な原因
    形状が読めない外部表。

対処
    形状を用意するか、ロール項を持つ表を使う。

.. _IY-O529:

IY-O529
-------

重大度: ワーニング

メッセージ::

    warning[IY-O529]: the nominal flight could not be simulated (<e>): stability and wind-model checks were skipped

意味
    公称飛行を計算できず、安定性と風モデルの確認を省いた。

主な原因
    公称の設定で飛行が失敗した。

対処
    括弧内のエラーを直す。

.. _IY-O530:

IY-O530
-------

重大度: ワーニング

メッセージ::

    warning[IY-O530]: <not_landed> of <value> wind-grid cases did not land within sim.max_time = <value> s: they are excluded from the landing distances, so the maximum landing distance is only a lower bound

意味
    風速グリッドに着地しなかったケースがある。

主な原因
    降下が遅い、``sim.max_time`` が短い。

対処
    最大着地距離は下限値になる。``sim.max_time`` と降下条件を確認する。

関連
    :ref:`sec-wind-grid-failed`

.. _IY-O531:

IY-O531
-------

重大度: ワーニング

メッセージ::

    warning[IY-O531]: <errored> of <value> wind-grid cases failed with an error (e.g. <first>): they are excluded from the landing distances, so the maximum landing distance is only a lower bound

意味
    風速グリッドにエラーで失敗したケースがある。

主な原因
    設定や空力表の不備による積分の失敗。

対処
    最大着地距離は下限値になる。メッセージ内のエラーを確認する。

関連
    :ref:`sec-wind-grid-failed`

.. _IY-O532:

IY-O532
-------

重大度: ワーニング

メッセージ::

    warning[IY-O532]: wind-grid case <value> m/s from <value>° (<value>): <e>

意味
    風速グリッドの 1 ケースがエラーで失敗した（最大 3 件を表示）。

主な原因
    ``IY-S`` のエラーを参照する。

対処
    括弧内のエラーに従う。

.. _IY-O533:

IY-O533
-------

重大度: ワーニング

メッセージ::

    warning[IY-O533]: <value> more wind-grid cases failed with an error (see the error column of dispersion.csv)

意味
    表示した以外にもエラーで失敗した風速グリッドのケースがある。

主な原因
    同上。

対処
    ``dispersion.csv`` の ``error`` 列を見る。

.. _IY-O534:

IY-O534
-------

重大度: ワーニング

メッセージ::

    warning[IY-O534]: <c>: they are kept in the statistics (conservative), so the landing distances include tumbling flights

意味
    分散計算に静的に不安定なサンプルがある。

主な原因
    摂動で静的余裕が負になる。

対処
    不安定な飛行も統計に含めるため、着地距離は保守的になる。静的余裕を増やす。

関連
    :ref:`sec-dispersion-unstable`

.. _IY-O535:

IY-O535
-------

重大度: ワーニング

メッセージ::

    warning[IY-O535]: <c>

意味
    分散計算に静的安定性を評価できないサンプルがある。

主な原因
    空力表から静的余裕を計算できない。

対処
    括弧内の理由に従う。

.. _IY-O536:

IY-O536
-------

重大度: ワーニング

メッセージ::

    warning[IY-O536]: <value> of <value> ballistic <what> fell broadside (angle of attack 60 to 120 deg for more than <value> s): the landing depends on the large-angle aerodynamics, which are not validated

意味
    分散計算で弾道降下が横向きに落ちたサンプルがある。

主な原因
    降下中の姿勢が安定しない。

対処
    着地は大迎角の空力に依存し、その空力は検証していない。

関連
    :ref:`sec-dispersion-broadside`

.. _IY-O537:

IY-O537
-------

重大度: ワーニング

メッセージ::

    warning[IY-O537]: <value>: <value> of <value> Monte Carlo samples did not land or failed (<value> did not land within sim.max_time = <value> s): the statistics are INCOMPLETE and the maximum landing distance is only a lower bound

意味
    モンテカルロに着地しなかった、または失敗したサンプルがある。

主な原因
    降下が遅い、摂動で失敗した。

対処
    統計は不完全で、最大着地距離は下限値になる。

関連
    :ref:`sec-mc-failure`

.. _IY-O538:

IY-O538
-------

重大度: ワーニング

メッセージ::

    warning[IY-O538]: <value>: only <value> landed samples: the statistics are rough

意味
    着地したサンプルが 30 未満で、統計が粗い。

主な原因
    ``dispersion.monte_carlo.samples`` が少ない。

対処
    サンプル数を増やす。

関連
    :ref:`着地距離のパーセンタイル <sec-mc-percentile>`

.. _IY-O539:

IY-O539
-------

重大度: ワーニング

メッセージ::

    warning[IY-O539]: KML: <what> left out (stale: <path> was written with a different configuration; rerun the command to include it)

意味
    KML に含める結果が古い設定で書かれたもので、KML から外した。

主な原因
    設定を変えた後に別のコマンドの結果が残っている。

対処
    コマンドを実行し直して結果を更新する。

.. _IY-O540:

IY-O540
-------

重大度: ワーニング

メッセージ::

    warning[IY-O540]: KML: <what> left out (<reason>)

意味
    KML に含める結果を読めず、KML から外した。

主な原因
    結果ファイルの欠損や破損。

対処
    該当のコマンドを実行し直す。

.. _IY-O541:

IY-O541
-------

重大度: ワーニング

メッセージ::

    warning[IY-O541]: ignisyeet.kml removed: it could not be rewritten without the flight (<k>)

意味
    飛行を除いた KML を書き直せず、``ignisyeet.kml`` を削除した。

主な原因
    出力先に書けない。

対処
    出力先の権限を確認する。

.. _IY-O542:

IY-O542
-------

重大度: ワーニング

メッセージ::

    warning[IY-O542]: resources.nice = <nice> could not be applied: <value>

意味
    ``resources.nice`` を適用できない。

主な原因
    優先度を下げる権限がない。

対処
    ``resources.nice`` を 0 にする。

.. _IY-O543:

IY-O543
-------

重大度: ワーニング

メッセージ::

    warning[IY-O543]: resources.nice is ignored on this platform

意味
    ``resources.nice`` はこのプラットフォームでは無視される。

主な原因
    Unix 以外で使っている。

対処
    ``resources.nice`` を 0 にする。

.. _IY-O544:

IY-O544
-------

重大度: ワーニング

メッセージ::

    warning[IY-O544]: failed: sample <value> (<value>): <value>

意味
    モンテカルロのサンプルが失敗した（最大 3 件を表示）。

主な原因
    ``IY-S`` のエラーを参照する。

対処
    括弧内のエラーに従う。


.. _IY-O545:

IY-O545
-------

重大度: ワーニング

メッセージ::

    warning[IY-O545]: the configuration has changed since the results were computed: summary.json (recorded <hash>, current <hash>); the report shows the current configuration next to the older results

意味
    ``report`` が読んだ結果は、今の設定ファイルとは別の設定で計算したものである。レポートの「Inputs」には今の設定を示すので、結果と入力が食い違う。

主な原因
    ``sim`` や ``dispersion`` を実行した後に、設定ファイル、機体のファイル、モータのファイルを書き換えた。実行時に ``--set`` を付けたが、``report`` には付けられない。

対処
    結果を作ったときと同じ設定に戻すか、``sim`` と ``dispersion`` を実行し直す。

関連
    :ref:`sec-cli-report`

.. _IY-O546:

IY-O546
-------

重大度: ワーニング

メッセージ::

    warning[IY-O546]: report.html could not be written: <reason>

意味
    ``output.html = true`` で自動的に書く HTML レポートを書けなかった。コマンド自体の結果は出力先に残っていて、終了ステータスにも影響しない。

主な原因
    出力先に書けない。``report.html`` と同じ名前のディレクトリがある。

対処
    出力先の権限と ``report.html`` の有無を確認し、``ignisyeet report`` で書き直す。

関連
    :ref:`cfg-output-html`、:ref:`sec-cli-report`

.. _IY-O547:

IY-O547
-------

重大度: ワーニング

メッセージ::

    warning[IY-O547]: <n> of <total> lookups beyond the aero table's Mach range (max Mach <value> > mach_max <mach_max>): coefficients are held at the edge; build the table up to at least Mach <need> (exit status 3, IY-O022)

意味
    :ref:`IY-O022` と同じ事象を ``summary.json`` と分散計算の出力の ``warnings`` に記録するもの。空力表のマッハ数の上限を超える参照があり、終了コードは 3 になる。

主な原因
    表の ``aero.mach_max`` が飛行の最大マッハ数より小さい。

対処
    メッセージが示すマッハ数まで表を作る。

関連
    :ref:`IY-O022`、:ref:`sec-aero-out-of-range`

.. _IY-O548:

IY-O548
-------

重大度: ワーニング

メッセージ::

    warning[IY-O548]: <n> of <total> lookups below the aero table's Mach range (first Mach <mach_min>): coefficients are held at the edge; build the table down to Mach 0 (exit status 3, IY-O023)

意味
    :ref:`IY-O023` と同じ事象を ``warnings`` に記録するもの。空力表のマッハ数の下限を下回る参照があり、終了コードは 3 になる。

主な原因
    表が 0 から始まっていない。

対処
    マッハ数 0 から表を作る。

関連
    :ref:`IY-O023`、:ref:`sec-aero-out-of-range`

.. _IY-O549:

IY-O549
-------

重大度: ワーニング

メッセージ::

    warning[IY-O549]: <n> of <total> lookups beyond the aero table's angle range (max |alpha| <a> deg > alpha_max <alpha_max> deg): the descent uses extrapolated coefficients; build the table up to 90 deg (exit status 3, IY-O024)

意味
    :ref:`IY-O024` と同じ事象を ``warnings`` に記録するもの。空力表の迎角の上限を超える参照があり、外挿した係数を使っている。終了コードは 3 になる。

主な原因
    表の ``aero.alpha_max_deg`` が小さい。弾道降下が大きな迎角になった。

対処
    メッセージの指示まで表を作る。

関連
    :ref:`IY-O024`、:ref:`sec-aero-out-of-range`

.. _IY-O550:

IY-O550
-------

重大度: ワーニング

メッセージ::

    warning[IY-O550]: <n> of <total> aero lookups used table nodes that depend on CFD cases that did not converge (<classes>; Mach <lo> to <hi>, |alpha| up to <a> deg): ... (exit status 3, IY-O034)

意味
    :ref:`IY-O034` と同じ事象を ``warnings`` に記録するもの。収束していない CFD ケース（履歴が ``converged`` と分類されても RANS の受け入れの判定が収束でないケースと、失敗して、履歴が収束していないと分類されたケースを含む）に依存する空力表のノードを飛行が使い、終了コードは 3 になる。

主な原因
    :ref:`IY-O034` を参照。

対処
    :ref:`IY-O034` を参照。

関連
    :ref:`IY-O034`、:ref:`sec-aero-quality`

.. _IY-O551:

IY-O551
-------

重大度: ワーニング

メッセージ::

    warning[IY-O551]: <n> of <total> aero lookups used table nodes outside the Mach range of the CFD cases (Mach <lo> to <hi>, |alpha| up to <a> deg; the CFD cases cover Mach <lo> to <hi>): the table holds the values of the nearest computed Mach number there ...

意味
    飛行が、CFD ケースのマッハ数の範囲の外にある空力表のノードを、空力が効く引き出しで使った。範囲の外では、表は最も近い計算済みマッハ数の値を保っている（CFD の結果をマッハ数の方向には外挿しない）。終了コードには影響しない。動圧が飛行の最大の 5 % に満たない引き出しだけが使ったときは、ワーニングにしない。

主な原因
    ``aero.cfd.machs`` が、動圧の大きい区間のマッハ数を覆っていない。静止から発射する飛行が通る低いマッハ数の領域は、動圧が小さいので、これだけではワーニングにならない。

対処
    その領域が飛行に効くなら、マッハ数のケースを追加する。ワーニングの括弧内が、外挿した領域を使った参照のマッハ数と迎角の範囲、動圧の最大値（飛行の最大動圧に対する比）である。

関連
    :ref:`IY-F507`、:ref:`sec-aero-quality`

.. _IY-O552:

IY-O552
-------

重大度: ワーニング

メッセージ::

    warning[IY-O552]: <n> of <total> aero lookups used table nodes of CFD cases whose convergence is unknown (Mach <lo> to <hi>, |alpha| up to <a> deg): ...

意味
    飛行が、収束の判定が付いていない CFD ケースに依存する空力表のノードを、空力が効く引き出しで使った。収束しているとも、していないとも言えない。終了コードには影響しない。動圧が飛行の最大の 5 % に満たない引き出しだけが使ったときは、ワーニングにしない。

主な原因
    ケースの結果（``done.json``）に収束の分類がない（RANS の受け入れの判定が収束でない結果なら、この状態ではなく収束していないケースになる。:ref:`IY-O034`）。あるいは、履歴が短くて判定できなかった。あるいは、ケースが失敗して係数がなく、使える履歴も残らなかった（表はそのケースを周りのケースから補っている）。

対処
    そのケースのディレクトリ（CFD の作業ディレクトリの下）の ``done.json`` を削除して ``ignisyeet aero --force`` を実行する。そのケースだけが解き直され、分類が付く。失敗したケースには ``done.json`` がない。``failed.json`` の理由を確かめ、原因を直して ``ignisyeet aero --force`` を実行すると、解き直される（:ref:`sec-cfd-resume`）。

関連
    :ref:`IY-F528`、:ref:`sec-aero-quality`

.. _IY-O553:

IY-O553
-------

重大度: ワーニング

メッセージ::

    warning[IY-O553]: the base drag of the aerodynamic table is the CFD base force (<cause>), "CFD base: unqualified cross-check": its grid and closure sensitivity are not evaluated by the run that made the table, and the flight rests on it; the model base and the CFD base force per Mach number are in the base record of cfd_report.json and of the table's provenance

意味
    飛行（分散計算では全ての実行）が使った空力表の底面抗力が、RANS が底面に積分した力である。``<cause>`` はその理由で、表の記録の ``cause``\ （``rans_base = "cfd"``、または履歴に部品ごとの ``CFx`` の列がなかったこと。一部のケースだけなら :ref:`IY-F505`、すべてのケースなら :ref:`IY-F506`）である。この底面抗力には適格性を確認していない相互比較の値のラベル（``CFD base: unqualified cross-check``）が付き（:ref:`sec-cfd-base-check`）、1 回の計算では、近い後流のメッシュとの関係も乱流モデルとの関係も確かめていない。表の記録（``provenance`` の ``base``）がそう示すとき、また記録のない表では、その表を作る設定が ``rans_base = "cfd"`` のとき（理由は ``rans_base = "cfd"``）に出る。
    記録のない表を外部の表（``aero.method = "table"``）として読んだときは、底面抗力が CFD の値であることを見分けられないので、この警告は出ない。終了コードは変わらない。``summary.json``、``dispersion_meta.json``、``dispersion_summary.json`` の ``aero_quality`` の ``base`` にもラベルが残る。

主な原因
    ``rans_base = "cfd"`` で作った空力表、または履歴に部品ごとの ``CFx`` の列がなかった RANS の空力表で飛行を計算した。

対処
    結果を相互比較の値として扱う。モデルの底面抗力で飛行を計算するときは、``rans_base`` を消すか ``"model"`` にして表を作り直す。終わったケースを使うのは、SU2 の設定、``rans_base``、メッシュが前と同じときだけなので、``rans_base`` を変えると RANS のケースはすべて解き直しになる。

関連
    :ref:`IY-F548 <IY-F548>`、:ref:`sec-cfd-base-check`、:ref:`sec-aero-quality`

.. _IY-O560:

IY-O560
-------

重大度: ワーニング

メッセージ::

    warning[IY-O560]: dispersion.monte_carlo.cn_scale = <value> and dispersion.monte_carlo.ca_scale = <value> are not used with aero_uncertainty = "table": the spread of the normal-force and axial families comes from the sigmas of <path>

意味
    ``aero_uncertainty = "table"`` のモンテカルロ解析で、``cn_scale`` か ``ca_scale`` が既定値（0.10 と 0.15）と違う値になっている。この方式は二つのキーを使わず、法線力と軸力のばらつきを不確かさの表の標準偏差だけから決める。ワーニングが出る値は、既定値と違うものだけである。終了コードには影響しない。

主な原因
    ``"scalar"`` のときに設定した値を、``"table"`` に切り替えたあとも残している。

対処
    表の標準偏差が、見込みたいばらつきを表しているか確かめる。``cn_scale`` や ``ca_scale`` で見込んでいた手法どうしの差やモデルの誤差は、表の行に書き足す。使わない値は、設定から外してもよい。

関連
    :ref:`sec-dispersion-aero-uncertainty`

.. _IY-O561:

IY-O561
-------

重大度: ワーニング

メッセージ::

    warning[IY-O561]: the standard deviation of the centre of pressure in <path> reaches <value> m, more than 10 % of the body length <length> m: check the unit (metres) of xcp_abs; the centre of pressure is not kept inside the body

意味
    不確かさの表の ``xcp_abs`` の最大値が、機体の全長の 10 % を超えている。3 標準偏差では圧力中心が機体の外に出る大きさである。圧力中心は、動かしたあとも機体の内側に収めない。終了コードには影響しない。

主な原因
    単位の取り違え（メートルの列にセンチメートルを書いた）。

対処
    ``xcp_abs`` の単位がメートルか確かめる。値が正しいなら、そのまま使ってよい。

関連
    :ref:`sec-aero-uncertainty-file`

.. _IY-O562:

IY-O562
-------

重大度: ワーニング

メッセージ::

    warning[IY-O562] Mach <mach>: <column> = <value> from <quantity>, its reported uncertainty is <percent> % of the value <value>, so the relative uncertainty is not resolved there; the row keeps this value, edit it if it is not what you want

意味
    ``cfd-uncertainty`` が書く行の ``cn_rel`` か ``ca_rel`` が、相対では意味を持たない値の不確かさから作られた。報告された不確かさ（3 段の GCI か最小二乗の不確かさ）が値の 100 % を超えている（``cfd-gci`` が ``not resolved`` と記した量を含む）か、値そのものが 0 に近い（絶対値が 0.001 未満）。相対の標準偏差は値で割って求めるので、値が小さいと極端に大きくなる。値は書き換えず、そのまま行に書く。終了コードには影響しない。

主な原因
    軸力 ``ca_cfd`` が 0 に近い亜音速の Euler の解。離散化の誤差が値そのものより大きい量。

対処
    その行の値を、手で見直す。離散化の誤差の絶対値を軸力全体で割った値や、手法どうしの差を見込んだ値に書き換えてもよい。

関連
    :ref:`sec-cfd-uncertainty`

.. _IY-O563:

IY-O563
-------

重大度: ワーニング

メッセージ::

    warning[IY-O563] Mach <mach>: <column> from <quantity> rests on a poor least-squares fit, sigma of the fit not below the mean change between the levels (the uncertainty is <factor> times the error estimate and the scatter, in place of the factor of safety); the row is written, check the fit in the cfd-gci result

意味
    ``cfd-uncertainty`` が書く行の列が、当てはめの悪い最小二乗の不確かさから作られた。当てはめの標準偏差が段の間の平均の変化以上で（``poor_fit``）、不確かさは安全係数の代わりに :math:`3\sigma/\Delta_\phi` 倍で大きくしてある。行はその値のまま書く。終了コードには影響しない。

主な原因
    段の値のばらつきが大きく、誤差の式が列を表していない。

対処
    ``cfd-gci`` の結果（JSON の ``least_squares``）で当てはめを確かめる。段を作り直してばらつきを減らすか、その行の値を手で見直す。

関連
    :ref:`sec-cfd-uncertainty`、:ref:`sec-cfd-gci-ls`

.. _IY-O564:

IY-O564
-------

重大度: ワーニング

メッセージ::

    warning[IY-O564]: <n> lookups outside the calibrated Mach range <lo>..<hi>: the edge correction is held

意味
    校正の Mach 範囲外を飛翔または分散が参照した。端の補正値を保持する。

対処
    参照と校正の適用範囲を確認する。範囲外の補正を精度の根拠にしない。

関連
    :ref:`sec-aero-calibration`

.. _IY-O565:

IY-O565
-------

重大度: ワーニング

メッセージ::

    warning[IY-O565]: calibration does not reduce the default cn_scale/ca_scale spread

意味
    校正してもスカラーの既定の不確かさの幅は縮まらない。

対処
    参照に適した不確かさの表を指定する。ignisyeet calibrate を参照する。

関連
    :ref:`sec-aero-calibration`

.. _IY-O063:

IY-O063
-------

重大度: エラー

参照 CSV を読み込めない、又は形式が不正である。列名、数値の有限性、正の σ、use の値と行を確認する。 詳細は :ref:`calibration` を参照する。

.. _IY-O064:

IY-O064
-------

重大度: エラー

quantity 又は unit が未知である。cna、ca0、xcp、cma と、それぞれに許された単位を指定する。 詳細は :ref:`calibration` を参照する。

.. _IY-O065:

IY-O065
-------

重大度: エラー

校正に必要な直径又は機体長が無い、又は正の有限値でない。--table 又は --diameter と --length で寸法を指定する。 詳細は :ref:`calibration` を参照する。

.. _IY-O066:

IY-O066
-------

重大度: エラー

model の無い参照行に --table が無い。未校正の表又はモデル値を与える。 詳細は :ref:`calibration` を参照する。

.. _IY-O067:

IY-O067
-------

重大度: エラー

参照行の Mach が未校正の表の範囲外である。範囲を含む表を用意する。 詳細は :ref:`calibration` を参照する。

.. _IY-O068:

IY-O068
-------

重大度: エラー

指定の適合モデル又は出力を計算できない。重みや適合結果が有限でない場合は、測定値、モデル値及び sigma_rel の大きさを確認する。校正する量の Mach 範囲の共通部分には 2 点以上が必要である。モデル名、異なる Mach の数、Cma に必要な CNa と xcp、及び不確かさの三つの量の LOO を確認する。 詳細は :ref:`calibration` を参照する。

.. _IY-O069:

IY-O069
-------

重大度: エラー

適用条件の scope が空である。機体、空力設定、参照値と適用範囲を記述する。 詳細は :ref:`calibration` を参照する。

.. _IY-O566:

IY-O566
-------

重大度: ワーニング

LOO RMS が未校正 RMS の 0.7 倍を超える、又は pointwise を指定した。過適合のリスクがある。未知の条件の精度と解釈せず、独立な測定で確かめる。 詳細は :ref:`calibration` を参照する。

.. _IY-O567:

IY-O567
-------

重大度: ワーニング

使用する異なる Mach が適合の最小点数に達しない。その量は校正せず倍率 1 又は移動量 0 とする。点数を増やすか、適用可能な単純なモデルを選ぶ。 詳細は :ref:`calibration` を参照する。

.. _IY-O568:

IY-O568
-------

重大度: ワーニング

使用する異なる Mach が 5 点未満である。少数点の LOO には大きな変動があり得る。適用範囲を限定し、測定を追加する。 詳細は :ref:`calibration` を参照する。

.. _IY-O569:

IY-O569
-------

重大度: ワーニング

メッセージ::

    warning[IY-O569]: a thrust-line tilt of <tilt_deg> deg changes the apogee by <min> to <max> % (pitch up, pitch down and both sides), more than <warn_percent> %: the flight is sensitive to the thrust line and to other disturbances near the rail exit, which the simulation does not fly; check the motor mount, raise the rail exit speed or the static margin, or spread dispersion.monte_carlo.thrust_misalignment_deg

意味
    設定した推力軸に ``sim.thrust_line_check.tilt_deg``\ （既定 0.5°）の傾きを四つの向きに加えた飛翔で、頂点高度の変化の大きいほうが ``sim.thrust_line_check.warn_percent``\ （既定 10 %）を超える。離脱速度や静安定余裕が小さく、推力軸の誤差と離脱直後の乱れで頂点高度が大きく変わる機体である。計算した頂点高度は、その乱れを含まない。

対処
    モータの取り付けの精度を確かめる。レールを長くするか推力重量比を上げて離脱速度を上げるか、静安定余裕を増やす。推力軸のばらつきを含めた幅は、モンテカルロ解析の ``thrust_misalignment_deg`` で見る。傾きとしきい値は ``[sim.thrust_line_check]`` で変えられ、``enabled = false`` で確かめなくなる（:ref:`cfg-sim-thrust_line_check-enabled`）。

関連
    :ref:`sec-thrust-line-check`

.. _IY-O570:

IY-O570
-------

重大度: ワーニング

メッセージ::

    warning[IY-O570]: research mode ([research]): <n> force(s), <m> moment(s), the roll-rate tracking act on the flight; the results are a study of these disturbances, not a prediction of the configured rocket

意味
    設定に ``[research]`` があり、研究用の外乱（力、モーメント、ロールの追従）を入れて飛ばした。外乱は機体のモデルにないもので、その大きさと向きは設定に書いた値である。結果は外乱の研究であり、設定した機体の予測ではない。終了ステータスは変えない。HTML レポートの見出しの下にも同じ注記が出る。

対処
    予測として使う結果は、``[research]`` を消すか ``research.enabled = false`` にして計算し直す。外乱が実際に働いた時刻と大きさは ``summary.json`` の ``research`` で確かめる。

関連
    :ref:`sec-research`、:ref:`cfg-research`

.. _IY-O571:

IY-O571
-------

重大度: ワーニング

メッセージ::

    warning[IY-O571]: <reason>, but <study> and the disturbances near the rail exit: the landing dispersion comes out too narrow; <fix> (dispersion.monte_carlo.thrust_misalignment_deg, of the order of 1 deg for a slow rail exit)

意味
    ``dispersion`` の名目の飛翔が離脱直後の乱れに敏感なのに、計算する落下分散が推力軸の誤差を含まない。
    敏感とみなすのは、推力軸の誤差への感度の確かめ（:ref:`sec-thrust-line-check`）がしきい値を超えたとき、または名目の飛翔の離脱速度が 25 m/s より小さいときである。
    ``<reason>`` は、成り立つほうを書く。感度の確かめなら ``a thrust-line tilt of <tilt_deg> deg changes the nominal apogee by <min> to <max> %, more than <warn_percent> %``、離脱速度なら ``the nominal rail exit speed <value> m/s is below 25 m/s`` である。両方が成り立つときは ``, and`` でつなぐ。
    ``<study>`` は、風の格子では「名目の機体だけを飛ばし、推力軸の誤差を含まない」、モンテカルロ解析では「``thrust_misalignment_deg = 0`` で推力軸の誤差を含まない」である。離脱直後の乱れで着地点が大きく変わる機体なので、着地点の広がりが小さく出る。終了ステータスは変えない。

対処
    モンテカルロ解析で ``dispersion.monte_carlo.thrust_misalignment_deg`` を与えて計算する（``<fix>``。風の格子では ``dispersion.mode = "monte_carlo"`` に替える）。目安は、離脱の遅い機体で 1° 程度である。保安域は、推力軸の誤差を含めた結果で考える。感度の確かめを ``sim.thrust_line_check.enabled = false`` で切ると、離脱速度による場合も含めて、この警告は出ない。

関連
    :ref:`sec-thrust-line-check`、:ref:`IY-O569`、:ref:`IY-O515`、:ref:`cfg-dispersion-monte_carlo-thrust_misalignment_deg`

.. _IY-O572:

IY-O572
-------

重大度: ワーニング

メッセージ::

    warning[IY-O572]: the ascent passed angles of attack where the coefficient table is statically unstable: first at t = <t> s (<alpha> deg, Mach <mach>[, motor burning]), <duration> s in all, static margin at the flown angle down to <margin> cal at <alpha> deg; the small-angle static margin does not describe this flight, which depends on the large-angle coefficients (not validated)

意味
    上昇中に、飛んだ迎角での圧力中心が重心より前にあった。小迎角の静安定余裕は正でも、その迎角では空気力のモーメントが迎角を広げる。

主な原因
    ランチャ離脱速度が小さく、横風による迎角が大きい。大迎角では胴体の横流れの力が増え、圧力中心が前へ動く。

対処
    この飛翔の頂点と着地点は、検証していない大迎角の係数で決まるので、予測として使わない。風の弱い条件で計算するか、離脱速度を上げる（レールを長くする、推力重量比を上げる）。
    係数表の圧力中心が重心に一致する迎角を ``aero_table.csv`` で確かめ、打上げ条件の風による迎角（:ref:`IY-O516`）がそれより十分小さいことを見る。終了ステータスは変えない。

関連
    :ref:`sec-lim-large-angle-ascent`、:ref:`IY-O516`、:ref:`IY-O515`

.. _IY-O573:

IY-O573
-------

重大度: ワーニング

メッセージ::

    warning[IY-O573]: <value> of <value> <what> (<descent>) passed angles of attack on the ascent where the coefficient table is statically unstable: these flights depend on the large-angle coefficients, which are not validated

意味
    落下分散のケースまたはサンプルのうち、上昇中に係数表が静的に不安定になる迎角で飛んだものがある（:ref:`IY-O572` と同じ判定）。

主な原因
    風の強いケースや、離脱直後の乱れが大きいサンプルで、迎角が大きくなった。

対処
    これらの飛翔は統計に残る。その着地点は検証していない大迎角の係数で決まるので、数が多いときは、着地点の広がりを保安域にそのまま使わない。数は ``unstable_angle_runs`` にある。終了ステータスは変えない。

関連
    :ref:`sec-lim-large-angle-ascent`、:ref:`IY-O572`
