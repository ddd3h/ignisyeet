.. _page-dev:

開発者向け
==========

IgnisYeet のソースの構成、ビルドとテスト、ドキュメントの作成、リリース、各リリースの履歴を述べる。
利用だけなら、この章は読まなくてよい。

.. _sec-dev-notes:

実装メモの置き場
----------------

利用者向けの章には、モデルと観測できる挙動だけを書く。計算の手順、ファイルの扱い、内部の定数といった実装の説明は、ソースコードのコメントに置く。
コメントは ``cargo doc --no-deps --document-private-items`` で読める（Python は docstring）。
:numref:`tbl-dev-notes` は、話題ごとの置き場である。

.. _tbl-dev-notes:

.. csv-table:: 実装メモの置き場
   :delim: ¦
   :header-rows: 1
   :widths: 40 60

   話題¦置き場
   設定の読み込み、設定の同一性の判定、係数表の再利用の条件¦``crates/cli/src/config.rs``、``crates/aero/src/table.rs``
   出力ファイルの書き出し¦``crates/cli/src/outfile.rs``
   KML の出力¦``crates/cli/src/kml.rs``
   作図（``ignisyeet-plot``）¦``python/plot.py`` の docstring
   STL の読み込みと形状の抽出¦``crates/geom/src/stl.rs``、``crates/geom/src/extract.rs``
   部品積み上げ法の係数表¦``crates/aero/src/model.rs``、``crates/aero/src/table.rs``
   パネル法のメッシュ、影響行列、解法¦``crates/panel/src/mesh.rs``、``influence.rs``、``solver.rs``、``supersonic.rs``
   CFD の SU2 設定ファイル¦``crates/cfd/src/su2cfg.rs``、``crates/cfd/src/su2_writer.py``
   CFD の壁面（STL、STEP、対称性、忠実度）¦``crates/cfd/src/surface.rs``、``stl_mesh.rs``、``step_mesh.rs``、``symmetry.rs``、``fidelity.rs``、``mesh_stl.py``、``mesh_step.py``、``stl_union.py``
   CFD の体積メッシュと境界層¦``crates/cfd/src/mesh.rs``、``mesh_gmsh.py``、``bl_layer.py``
   CFD のケースの実行、収束の判定、再開¦``crates/cfd/src/runner.rs``、``history.rs``、``case.rs``
   CFD の力の積分と係数表の作成¦``crates/cfd/src/forces.rs``、``table.rs``、``general.rs``、``asymmetry.rs``
   運動方程式と数値積分、ステップ内の事象¦``crates/sim/src/flight.rs``、``stepper.rs``、``integrator.rs``
   落下分散の乱数とサンプルの割り当て¦``crates/sim/src/dispersion.rs``

エラーコードとドキュメントの対応は :ref:`sec-dev-error-codes` にある。

.. _page-dev-architecture:

構成
----

.. _sec-dev-crates:

クレート構成
~~~~~~~~~~~~

計算は Rust のワークスペース（``crates/``）の 6 つのクレートで行い、作図は Python（``python/plot.py``）が受け持つ。
:numref:`fig-arch-crates` は、クレートの依存とデータの流れである。

.. _fig-arch-crates:

.. figure:: /_generated/tikz/arch_crates.*
   :width: 80%

   クレートの依存（実線の矢印は依存する向き）と、出力ファイルから作図へのデータの流れ（破線）。

.. csv-table:: クレートの役割
   :delim: ¦
   :header-rows: 1
   :widths: 14 86

   クレート¦役割
   ``geom``¦STL の入出力、機軸の決定、断面の切り出し、フィンの抽出、サンプル形状
   ``aero``¦標準大気、部品積み上げ法の空力モデル、係数表（保存・内挿・外挿）
   ``panel``¦パネル法の空力解析（亜音速の Morino 法、超音速の局所傾斜法）
   ``cfd``¦CFD による空力解析（gmsh のメッシュ、SU2 のケースの実行、係数表の作成）
   ``sim``¦推力曲線、6 自由度の飛翔と積分法、風・大気・重力、座標変換、落下分散
   ``cli``¦``ignisyeet`` コマンド、設定ファイル、出力ファイル、端末の表示

.. _sec-dev-flow:

データの流れ
~~~~~~~~~~~~

CFD で係数表を作る処理の流れを :numref:`fig-cfd-pipeline` に示す。
表面を STL から作る場合は、修復した STL を和集合にしたあとで壁面を作り直す。
基準の回転体から作る場合は、半径分布とフィン寸法から立体を作り直す。
どちらも体積メッシュと SU2 のケースに進み、解いた結果を機体軸の係数に直して係数表にする。

.. _fig-cfd-pipeline:

.. figure:: /_generated/tikz/cfd_pipeline.*
   :width: 100%

   CFD の係数表を作る処理。青は Rust、橙は Python（gmsh、OpenCASCADE、Manifold）、灰は入出力ファイルである。

.. _sec-dev-tree:

ディレクトリ構成
~~~~~~~~~~~~~~~~

リポジトリの主なファイルとディレクトリを :numref:`fig-directory-tree` に示す。

.. _fig-directory-tree:

.. figure:: /_generated/tikz/directory_tree.*
   :width: 100%

   リポジトリの構成。フォルダのアイコンはディレクトリ、紙のアイコンはファイルを表す。

.. _sec-dev-error-codes:

エラーコードとドキュメントの対応
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

エラーとワーニングのコード ``IY-<領域><番号>`` は、コード 1 つにつき 1 つのページ（``doc/source/errors/<領域>.rst`` の節）を持つ。
領域の文字とファイルの対応は ``C``\ （config）、``G``\ （geometry）、``A``\ （aero）、``S``\ （sim）、``O``\ （cli）、``F``\ （cfd）、``I``\ （install）である。
番号は 001〜499 がエラー、500〜999 がワーニングである。

設定キーは、キーごとに設定ファイルの章にラベル ``cfg-<表の名前>-<キー>`` を持つ。
コードと文書の対応、設定キーと文書のラベルの対応は、テストが確かめる。その内容は :ref:`sec-testing-codes` にある。

.. _page-dev-build-release:

ビルドとリリース
----------------

.. _sec-dev-build:

ソースのビルドとテスト
~~~~~~~~~~~~~~~~~~~~~~

必要なものは、Rust（stable、最低 1.87）と ``cargo`` である。作図には Python 3.10 以上と、``uv`` または ``venv`` と ``pip`` を使う。

.. code-block:: sh

   cargo build --release
   cargo test --release
   cargo clippy --all-targets -- -D warnings
   cargo fmt --all -- --check
   cargo doc --no-deps --document-private-items   # 実装メモ（rustdoc）を読む
   bash scripts/test-install-codes.sh              # install.sh のエラーコード

作図の単体テストは ``uv run --project python python -m unittest discover -s python`` で実行する。
書式は ``rustfmt.toml``\ （``max_width = 160``）、Rust のツールチェーンは ``rust-toolchain.toml`` で定める。

テストの種類、実行のしかた（SU2、gmsh、MPI を使うテストを含む）、確かめる内容は :ref:`page-testing` にある。

.. _sec-doc-build:

ドキュメントのビルド
~~~~~~~~~~~~~~~~~~~~

このドキュメント（Sphinx）は ``doc/`` にある。図は TikZ（LuaLaTeX + dvisvgm）と matplotlib で作る。
matplotlib の図に使うデータは本体を実行して作る（``make data``。最初に ``cargo build --release`` も走る）。
``make html`` と ``make pdf`` はどちらも、これらの図とデータを作り直してから文書を生成する。

.. code-block:: sh

   cd doc
   make html             # HTML を生成する。build/html/index.html を開く
   make pdf              # PDF を生成する。doc/build/latex/ignisyeet.pdf ができる

``make html`` は警告をエラーとして扱う（``-W``）。Python の環境は uv でも pip でも用意できる。
Makefile は既定では ``uv run --project .`` 経由で ``sphinx-build`` と ``python`` を呼ぶ（初回に依存パッケージが自動で入る）。

.. code-block:: sh

   # pip の場合: 仮想環境に入れて、PY を空にすると有効な環境の sphinx-build / python をそのまま呼ぶ
   python3 -m venv .venv && . .venv/bin/activate
   pip install -r doc/requirements.txt
   make html PY=
   make pdf  PY=

必要なソフトウェアは次のとおりである。

.. csv-table::
   :delim: ¦
   :header-rows: 1
   :widths: 30 70

   ソフトウェア¦用途
   Rust（``cargo``）¦図のデータを作る本体のビルドと実行
   LuaLaTeX（luatexja）と dvisvgm¦TikZ 図（HTML 用の SVG と PDF 用の PDF）
   inkscape¦ロゴ（SVG）を PDF に変換する（PDF 版のみ）
   upLaTeX、dvipdfmx、latexmk¦PDF 版の組版。TeX Live なら ``texlive-lang-japanese`` など日本語関連のパッケージを含めて入れる
   IPAex フォント¦図と PDF 本文の日本語

PDF の組版中に LaTeX がエラーで止まったときは、``doc/build/latex/ignisyeet.log`` を開き、``!`` で始まる行とその直後の行番号を確認する。
多くはパッケージ不足かフォント不足である。原因を直したあと、もう一度 ``make pdf`` を実行すればよい。

ページ名を変えるときは、``web/src/redirects.json`` に元の URL と新しいページの対応を書く。転送ではアンカーも引き継がれる。

.. _sec-site-build:

ウェブサイトのビルド
~~~~~~~~~~~~~~~~~~~~

公開するサイトは、トップページと R&D のページ（``web/``、Astro）と、このドキュメント（``doc/``、Sphinx）でできている。
ドキュメントは ``/docs/`` に置き、それ以外はサイトの直下に置く。
``scripts/build_site.sh`` は両方をビルドして ``site/`` にまとめ、転送ページとリンクの切れを調べ、検索エンジン向けの ``sitemap.xml`` と、サイト全体の検索の索引を作る。

.. code-block:: sh

   scripts/build_site.sh              # site/index.html ができる
   SKIP_DOC=1 scripts/build_site.sh   # doc/build/html の既存のビルドを使う

上のドキュメントのビルドに必要なソフトウェアに加えて、Node.js（版は ``web/.nvmrc``）が要る。
R&D の報告書は ``web/src/content/research/<番号>/`` に置く。論文の HTML は ``web/scripts/make_tr_page.py``（LaTeX の論文）または ``web/scripts/make_typst_tr_page.py``（Typst の論文）で作り、生成物をコミットする。
リンクを共有したときの表示（題名、説明、画像）は、英語のページと日本語のページで共通で、英語である。画像（``web/public/research/<番号>/ogp.png``）は ``web/scripts/make_tr_ogp.py`` で作り、生成物をコミットする。この画像がない報告書があると、サイトのビルドは止まる。
トップページの回る機体（``web/public/landing/`` の ``rocket.mp4``、``rocket.webm``、``rocket-poster.webp``）は ``web/scripts/make_rocket_loop.sh`` で作り、生成物をコミットする。
``examples/sample_rocket.stl`` を、作り物の気流（計算結果ではない）のなかで回る姿として Blender で描き、ffmpeg で動画にまとめる（どちらも要る。描画に 10 分ほどかかる）。
環境変数 ``ROCKET_GIF`` にファイル名を渡すと、サイトの外で使う GIF（約 5 MB）も作る。

.. _sec-dev-doc-scripts:

図とデータのスクリプト
~~~~~~~~~~~~~~~~~~~~~~

``doc/scripts/`` のスクリプトは、ドキュメントの図とデータを作る。保存済みのデータは ``doc/data/`` にある。

.. csv-table:: ``doc/scripts/`` のスクリプト
   :delim: ¦
   :header-rows: 1
   :widths: 34 66

   スクリプト¦内容
   ``build_tikz.py``¦``doc/figures/tikz/*.tex`` を SVG と PDF にする
   ``make_plots.py``¦matplotlib の図を作る（本体の出力と ``doc/data/`` を読む）
   ``make_screens.py``¦端末の出力を疑似端末で受け、画面を PNG にする
   ``make_ogp.py``¦リンクの共有用画像を作る
   ``extract_cfd_fields.py``、``cfd_axial_split.py``¦終わった CFD の実行から、図に使う流れの場とフィンの面ごとの軸力を取り出す
   ``basic_finner_cfd.py``、``basic_finner_compare.py``¦Basic Finner の CFD と係数表を、実測と比べる
   ``rans_*.py``¦RANS の検証の実行と集計（平板、円錐、サンプル機体、メッシュ、粗さ補正）
   ``base_crosscheck.py``¦Basic Finner の RANS の係数表の、近い後流の箱を置かない実行と置いた実行から、CFD の底面の力とモデルの底面抗力の相互比較の表を作る
   ``perf_profile.sh``¦各段階の実行時間とプロファイルを測る（結果は ``doc/data/perf/``）
   ``cost_measure.py``¦各段階の時間、CPU 時間、メモリ、スレッド数への依存を測る（結果は ``doc/data/cost/``。:ref:`page-cost` の表と図の元になる）

.. _sec-dev-reproduce:

検証の再現
~~~~~~~~~~

:ref:`page-vv` の式と数値解法の検証は、リポジトリの直下で ``cargo test --release`` を実行すると再現できる。
SU2 を使う比較はテストに含まれず、CFD ツールを入れた環境で別に実行した結果である。どのテストが何を確かめるかは :ref:`page-testing` にある。

CFD と RANS の計算結果は ``doc/data/cfd/`` に、Basic Finner の実測値、計算の出力、比較の表と各数値の出典は ``doc/data/validation/basic_finner/`` に、計算時間とメモリの測定は ``doc/data/perf/`` と ``doc/data/cost/`` に保存してある。
:ref:`page-vv-validation` の表と図は、これらの値から作る。
Basic Finner の計算に使った設定と形状は ``examples/basic_finner/`` にある。
サンプル機体の係数表と飛翔の結果は、``examples/`` の設定ファイルを :ref:`page-tutorial` の手順で実行して得る。

.. _sec-development:

CI とリリース
~~~~~~~~~~~~~

**リリースとバージョン。** IgnisYeet のバージョンは ``Cargo.toml`` の ``[workspace.package] version``\ （``ignisyeet --version`` で表示される値）で決まり、
GitHub では同じ番号のタグ ``vX.Y.Z`` と GitHub Release で管理する。インストーラの user は、
``--version`` を指定しなければ最新のリリースを入れる。

**CI。** push とプルリクエストでは、ワークフロー ``ci.yml`` が ``cargo build --release --locked`` と ``cargo test --release --locked`` を実行する。
続けて、例題で ``geom``、``aero``、``sim``、風の格子の ``dispersion``、モンテカルロの ``dispersion``、``python/plot.py`` を通しで動かし、
``python/plot.py`` の単体テスト（``python/test_plot.py``）を実行し、``sim.max_time`` を短くした飛翔が終了ステータス 3 で終わることを確かめる。
clippy は ``-D warnings``、rustfmt は ``--check`` で実行し、違反があるとジョブが失敗する。
ShellCheck（``install.sh`` と ``scripts/*.sh``）も、指摘があるとジョブが失敗する。誤検出は、理由を書いた ``# shellcheck disable=SCxxxx`` の行で個別に除く。
別のジョブが、必要な最低の Rust の版 1.87 で ``cargo build --locked`` を実行する。

ワークフロー ``site.yml`` は、プルリクエストと ``main`` への push で ``scripts/build_site.sh`` を実行する。ドキュメントは警告をエラーとして（``-W``）ビルドし、転送ページとリンクの切れも調べる。
GitHub Pages への公開は ``main`` への push（と手動の実行）のときだけで、プルリクエストではビルドだけを行う。
ワークフローが使う Action は、コミットの SHA で固定している。

**リリース。** タグ ``v*`` を push すると、ワークフロー ``release.yml`` が次の処理を行う。

#. タグと ``Cargo.toml`` のバージョンが一致することを確かめる（一致しなければ失敗する）。
#. 4 つのターゲット向けにバイナリを作る。Linux は musl で静的にリンクするので、ディストリビューションによらず動く。
   ``x86_64-unknown-linux-musl`` と ``aarch64-unknown-linux-musl`` は Ubuntu（cargo-zigbuild）で作り、前者だけテストを実行する（後者はクロスビルド）。
   ``x86_64-apple-darwin``\ （Intel）と ``aarch64-apple-darwin``\ （Apple Silicon）は macOS で作り、テストを実行する。
#. ``scripts/package-release.sh`` で ``ignisyeet-<バージョン>-<ターゲット>.tar.gz`` と SHA-256 を作る。
   中身はバイナリ（``bin/ignisyeet``）、例題（Git で管理しているファイルだけ）、作図スクリプト（``python/plot.py`` と、依存関係の一覧および固定した版 ``uv.lock`` ``plot-constraints.txt``）、
   ``LICENSE``、``NOTICE``、``CITATION.cff``、``README.md`` である。
   アーカイブは GNU tar で、ファイルの順序、時刻（``SOURCE_DATE_EPOCH``、既定は 0）、所有者を固定して作る。macOS のビルドでは ``gnu-tar`` を入れる。
#. GitHub Release を作り、すべての配布物、チェックサム、``install.sh`` を添付する。
   リリースノートは前のタグからのコミットを Conventional Commits の種類（feat、fix、docs など）ごとにまとめて作る。

新しいバージョンを出すときは、``Cargo.toml``\ （と ``CITATION.cff`` などの表記）のバージョンを上げてコミットし、
同じ番号のタグを付けて push する。

.. code-block:: sh

   git tag v0.5.2
   git push origin v0.5.2

.. _sec-release-history:

リリース履歴
------------

v0.1.0 から v0.5.2 までの実装の違いを、リポジトリの記録（タグとコミット）から整理する。
v0.1.0 は C++ の試作であり、v0.2.0 以降は Rust で書き直した現在の実装である。

:numref:`tbl-release-compare` は、v0.4.0 までの四つのリリースの比較である（v0.5.0 の大きさは、その節にある）。
行数は、リポジトリ内の Rust（``.rs``）、C++（``.cpp``、``.hpp``。同梱の外部ライブラリ ``toml.hpp`` を除く）、Python（``.py``）のファイルの全行を数えたもので、テスト、空行、コメントを含む。
ドキュメントは数えない。

.. _tbl-release-compare:

.. list-table:: リリースごとの比較
   :header-rows: 1
   :widths: 16 21 21 21 21

   * - 項目
     - v0.1.0
     - v0.2.0
     - v0.3.0
     - v0.4.0
   * - 日付
     - 2025-06-10
     - 2026-10-04
     - 2026-10-04
     - 2026-10-13
   * - 言語
     - C++17
     - Rust と Python
     - Rust と Python
     - Rust と Python
   * - 構成
     - ヘッダとソースの群（Makefile）
     - 5 クレート
     - 6 クレート
     - 6 クレート
   * - 本体の行数
     - 約 6,600（C++）
     - 約 9,200（Rust）
     - 約 15,000（Rust）
     - 約 42,800（Rust）
   * - Python の行数
     - 0
     - 約 1,200
     - 約 2,200
     - 約 11,800
   * - テスト
     - 試験用プログラム 5 本
     - ``#[test]`` 73 件
     - ``#[test]`` 157 件
     - ``#[test]`` 594 件
   * - 形状の入力
     - なし
     - STL
     - STL
     - CAD（STEP、IGES、BREP）または STL
   * - 空力
     - 設定で与える係数
     - 部品積み上げ法、パネル法、外部の表
     - 前のリリースに加え CFD（SU2）
     - 前のリリースに加え六成分の準定常空力
   * - CFD
     - なし
     - なし
     - Euler。RANS は未検証
     - Euler と RANS。CAD の壁面
   * - 積分法
     - Euler、leapfrog、RK4、RK45
     - RK4、RK45
     - RK4、RK45、DOP853
     - RK4、RK45、DOP853
   * - 降下
     - パラシュートの抗力の計算
     - 弾道、パラシュート
     - 弾道、パラシュート
     - 弾道、パラシュート、二段開傘
   * - 落下分散
     - 宣言のみ
     - 風の格子、モンテカルロ
     - 風の格子、モンテカルロ
     - 前のリリースに加え保安距離の手順
   * - ドキュメント
     - 開発メモのみ
     - rst 14 ファイル
     - rst 16 ファイル
     - rst 36 ファイル

v0.1.0（C++、2025-06-10）
~~~~~~~~~~~~~~~~~~~~~~~~~

**実装。** C++17 で書いた 6 自由度の飛翔計算の試作である。``Makefile`` と ``CMakeLists.txt`` でビルドし、物理（ベクトル、クォータニオン、状態、重力、大気）、シミュレーションエンジン、機体、出力の各部を ``include/`` と ``src/`` に分ける。
設定は TOML（``parameter.toml``）、出力は CSV、JSON Lines、バイナリである。同梱の ``toml.hpp`` を除くソースは約 6,600 行で、試験用のプログラムが 5 本ある（重力、大気、最小構成）。
``src/`` には ``main.cpp`` のほかに試作段階の ``main_old.cpp``、``main_new.cpp``、``main_v3.cpp``、``main_v3_simple.cpp`` が残っており、エントリポイントは一つにまとまっていない。

**主な機能。** 重力は一様、高度依存、自転する地球の三段階、大気は定数、標準大気、風と突風を含む動的な大気の三段階から選ぶ。積分法は Euler、leapfrog、RK4、適応刻みの RK45 である。
空力は、設定ファイルで与える係数から力とモーメントを求める基本的なモデルである。STL のパスは設定の項目にあるが、形状の読み込みは実装されていない。落下分散の解析は宣言だけで、実装がない。

v0.2.0（Rust への書き直し）
~~~~~~~~~~~~~~~~~~~~~~~~~~~

**実装。** Rust のワークスペースに書き直し、C++ のコードは引き継いでいない。クレートは ``geom``、``aero``、``panel``、``sim``、``cli`` の 5 つで、作図は Python（``python/plot.py``）が受け持つ。
Rust は約 9,200 行、Python は約 1,200 行、``#[test]`` は 73 件である。ライセンスは GPL-3.0-or-later で、Sphinx による日本語のドキュメント（rst 14 ファイル）を備える。

**前のリリースからの新しい点。**

* 入力が、パラメータファイルから、機体の STL、質量特性、推力曲線（RASP の ``.eng``）、射場の条件になった。機軸の決定、胴体の半径分布、フィンの検出を STL から行う。
* 空力係数を Mach 数と迎角の格子で一度だけ計算して表にし、飛翔ではこの表を内挿・外挿する。方法は部品積み上げ法（Barrowman 法）、パネル法、外部の表の三つである。
* 平らな地球と自転する地球（ECEF）、一様・逆二乗・J2 の重力、標準大気 1976、一定・べき乗・対数・高度表の風を扱う。
* 落下分散を、風速と風向の格子とモンテカルロ法（1σ と 3σ の誤差楕円）で並列に求め、弾道落下とパラシュート降下の両方で評価する。KML を出力する。
* コマンドは ``geom``、``aero``、``sim``、``dispersion``、``sample-stl`` である。

v0.3.0
~~~~~~

**実装。** v0.2.0 の構成に ``cfd`` クレートを加えた 6 クレートである。Rust は約 15,000 行、Python は約 2,200 行、``#[test]`` は 157 件で、ドキュメントは rst 16 ファイルである。

**前のリリースからの新しい点。**

* CFD による係数表（``aero.method = "cfd"``）を加えた。機体の形状を OpenCASCADE の立体に作り直し、gmsh でメッシュを切り、SU2 の Euler 方程式で Mach 数と迎角の行列を解く。RANS も選べるが、このリリースでは検証していない。``ignisyeet cfd-check`` で CFD のツールを確かめる。
* 積分法に DOP853 を、姿勢の積分に Lie 群の方法を加えた。地面の近くの風の滑らかな接続も加えた。
* 計算に使うスレッド、メモリ、優先度を ``[resources]`` で制限できる。
* ``curl | bash`` で入れるインストーラ（``install.sh``）と、タグごとのリリース用アーカイブの作成を加えた。

v0.4.0
~~~~~~~~~~~~~~~~

**実装。** クレートの構成は v0.3.0 と同じ 6 つである。Rust は約 42,800 行、Python は約 11,800 行、``#[test]`` は 594 件で、ドキュメントは rst 36 ファイル（付録のエラーコード 8 ファイルを含む）である。
ドキュメントは、利用、設定、手順、モデル、検証と妥当性確認を順に読む一冊の構成に改めた。

**前のリリースからの新しい点。**

* 機体の入力に CAD のファイル（``rocket.cad``。STEP、IGES、BREP）を加えた。STL（``rocket.stl``）も使える。CFD では、CAD の B-rep をそのまま壁面にできる（``surface = "step"``）。
* RANS を、プリズム層のメッシュ、軸力の補正、収束の判定とともに使える形にした。RANS の検証の範囲は、平板、円すい、フィンなし胴体、サンプル機体のメッシュの収束と Euler との相互比較である。
* 六成分の準定常空力を加えた。減衰、見かけ質量、Magnus 力、誘導ロール、フィンの取り付け角、ロール共振の確認を含み、横滑り角を含む係数表を使う。
* 降下に二段開傘（ドローグとメイン）を加えた。
* 落下分散に、着地距離の百分位数（P99.9）、乱数の打ち切り（``dispersion.monte_carlo.truncate_sigma``）、保安距離の手順を加えた。
* Basic Finner を、STEP と STL の形状、計算の設定とともに ``examples/basic_finner/`` に加え、超音速の範囲で実測と比べた（妥当性確認）。ほかの比較は手法どうしの相互比較である。
* ``--set KEY=VALUE`` と ``--out DIR`` を ``geom``、``aero``、``sim``、``dispersion`` に加えた。
* エラーとワーニングに ``IY-<領域><番号>`` のコードを付け、コードごとに原因と対処のページを設けた。
* インストーラは、``--cfd`` で SU2 を実行する CPU 向けにコンパイルするようにした（conda-forge のバイナリは ``--su2-binary``）。

v0.5.0
~~~~~~

**日付。** 2026-12-03 にリリースした。

* 校正モード。自分の参照に適合させた Mach 数依存の補正を任意で使える。``calibrate`` で必要な補正量、leave-one-Mach-out 誤差と必要性を求め、Basic Finner の例で読み方を示す。参照への適合であり、妥当性確認ではない（:ref:`calibration`）。

**実装。** クレートの構成は v0.4.0 と同じ 6 つである。Rust は約 76,200 行、Python は約 31,800 行（うち ``research/`` の技術報告のスクリプトが約 14,600 行）、``#[test]`` は 1,117 件で、ドキュメントは rst 37 ファイル（付録のエラーコード 8 ファイルを含む）である。

このリリースでは、RANS の結果が数値の設定にどれだけ敏感かを調べ、その結果に基づいて既定の設定を改めた。翼端と底面の不確かさは解消しておらず、実測との食い違いとともに記録した（:ref:`sec-lim-cfd-open`、:ref:`sec-lim-benchmark`）。
Basic Finner の :math:`C_{N\alpha}`、:math:`C_{m\alpha}`、:math:`x_{cp}`、:math:`C_{X0}` を実測と 1 % で一致させる目標は、どの量でも達していない。

**結果が変わる変更。**

* RANS の既定の数値設定を、制限関数 ``limiter = "venkatakrishnan"``\ （節点ごとの制限関数）と無次元の定式化 ``nondimensional = true`` にした。v0.4.0 の RANS は、辺ごとの Van Albada の制限関数と SI 単位で解いていた。
  ``nondimensional`` を書かなければ、RANS の ``scheme = "roe"`` と ``"hllc"`` は無次元で、``scheme = "jst"`` と Euler は SI 単位で解く。明示した ``false`` はそのまま SI 単位で解く。二つのキーは別々に決まり、片方だけを書くと、もう片方は新しい既定のままである。v0.4.0 の RANS と同じ制限関数と単位で解くには、``limiter = "van_albada_edge"`` と ``nondimensional = false`` の両方を書く（:ref:`sec-cfd-int-discretization`）。
  メッシュは次の二つの項目のとおりなので、この二つのキーだけでは v0.4.0 と同じメッシュにはならない。
* 複数の Mach 数の RANS は、Mach 数ごとにメッシュを作り、最初の層の高さをその Mach 数の流れで決める。v0.4.0 は、最大の Mach 数で決めた一つのメッシュですべての Mach 数を解いていた（:ref:`sec-cfd-prism-per-mach`）。
* RANS で CAD のモデル（``surface = "step"``）を解くとき、フィンの翼端の面の縁を ``wall_size`` の 0.14/1.5 倍に細かくするようにした（``aero.cfd.tip_refinement``、書かなければ有効）。できたメッシュが品質の条件を満たさないときは細かくしないメッシュを使い、:ref:`IY-F516 <IY-F516>` を出す。
  Basic Finner ではセル数が約 7 割増え、法線力が 0.3〜4 % 変わる。``tip_refinement = false`` で細かくしないメッシュになる（:ref:`sec-cfd-tip-edges`）。
* フィンの後縁の底面抗力（``rocket.fin_te = "square"``）を、フィンの平均の厚さではなく、後ろ向きの後縁の面の幅から求めるようにした。くさび断面のように後縁が平均の厚さより厚いフィンでは、部品積み上げ法、パネル法、Euler、RANS（``rans_base = "model"``）の軸力が大きくなる。
  Basic Finner の部品積み上げ法の :math:`C_{X0}` は Mach 1.077 で 0.042、4.3 で 0.010 増える。厚さが一定のフィンでは変わらない（サンプル機体の軸力の変化は :math:`10^{-6}` 未満）。後縁の幅は ``geometry.json`` の ``te_thickness`` に記録し、``rocket.fin_override.te_thickness`` で変えられる。
* CFD のケースの終わり方を、収束の分類（次の項）に合わせた。早期終了は分類が ``converged`` になるまで待つ。止める条件を満たさずに反復の上限や時間の上限で終わったケースは、分類が ``diverged`` か ``unknown`` なら失敗とし、それ以外は分類つきで受け入れる（:ref:`IY-F529 <IY-F529>`）。RANS の ``rans_verdict`` には、この受け入れを表す ``not_converged`` が加わった（:ref:`sec-cfd-int-convergence`、:ref:`sec-cfd-int-rans-accept`）。
* プログラムとモデルのバージョンが上がったので、キャッシュした係数表は、手法（部品積み上げ法、パネル法、Euler、RANS）によらずすべて作り直される。CFD のケースは、SU2 の設定（メッシュのファイルの場所を含む）、``rans_base``、メッシュが変わらなければ再利用する。RANS の既定の変更、Mach 数ごとのメッシュ、翼端の細分化で、設定やメッシュの変わる RANS のケースは解き直しになる。
  v0.4.0 の作業ディレクトリから再利用したケースは収束の分類を持たないので、状態が ``unknown`` になる（:ref:`IY-O552`）。ただし、RANS の判定が停滞、振動、受け入れ（未収束）のケースは、収束していないケースになる（:ref:`IY-O034`）。どちらも ``cfd-gci`` の条件 G4 を満たさない。分類を付けるには、そのケースの ``done.json`` を消して ``aero --force`` で解き直す（:ref:`sec-cfd-resume`）。

**新しい点。**

* 収束の分類：Euler と RANS の各ケースを、すべての方程式の残差と係数の履歴から ``converged``、``unfinished``、``stalled``、``limit_cycle``、``diverged``、``unknown`` に分類し、``cfd_cases.csv``\ （列 ``convergence``、``worst_equation``、``worst_equation_drop``、``coefficient_half_range_max``）と ``cfd_report.json`` に記録する。収束しなかったケースは、分類ごとに実行の最後の警告（:ref:`IY-F528 <IY-F528>`）に並ぶ（:ref:`sec-cfd-int-classification`）。
* 係数表の出所と品質：係数表の付随ファイル（形式 5）に、表の出所（手法、バージョンとコミット、CFD の解法、流れのモデル、制限関数、定式化、Mach 数ごとのメッシュ）、CFD のケースが覆う範囲、ノードごとの由来と収束の状態を記録する。ノードが収束しているのは、依存するすべてのケースで、履歴の分類が収束で、RANS のケースでは受け入れの判定（``cfd_cases.csv`` の ``rans_verdict``）も収束のときだけである。早期終了した Euler のケースは、分類が ``converged`` なので収束したケースである。
  ``sim`` と ``dispersion`` は、使ったノードの集計を ``aero_quality`` に書く。収束していない CFD のケースに依存するノードを、動圧が最大の 5 % 以上の引き出しで使うと、終了ステータス 3 で終わる（:ref:`IY-O034`）。CFD の Mach 数の範囲の外のノードは警告にする。``ignisyeet report`` は表の出所と、ノードの由来の図を示す（:ref:`sec-aero-quality`）。
  CFD の係数表は、軸力の CFD の部分と経験式の増分の内訳 ``aero_drag_cfd.csv`` も書く（:ref:`sec-file-drag-cfd`）。
* CFD のケースの記録と再開：失敗したケースは理由と分類を ``failed.json`` に残し、表が作れずに終わる実行でも ``cfd_cases.csv`` と ``cfd_report.json`` を書く。一つのケースだけを解き直すには、その ``done.json`` を消して ``aero --force`` を実行する（:ref:`sec-cfd-resume`）。
  ケースを止めるときは SU2 に出力を書いて終わるよう頼み（:ref:`IY-F530 <IY-F530>`、:ref:`IY-F531 <IY-F531>`）、出力ファイルが途中で切れていればそのケースを解き直す（:ref:`IY-F124 <IY-F124>`、:ref:`IY-F125 <IY-F125>`）。RANS のリスタートファイルには定式化を記録し、定式化の違う解は初期値に使わない（:ref:`IY-F532 <IY-F532>`）。
* メッシュ：``aero.cfd.size_factor`` で、メッシュの長さの目標値をすべて同じ倍率にした相似なメッシュを作れる（:ref:`sec-cfd-size-factor`）。
  メッシュの品質の警告は、最も悪い 1 個のセルではなく、品質の悪いセルの割合で出す。SICN が 0.01 未満の四面体が 10 万分の 1 を超えるとき :ref:`IY-F514 <IY-F514>`、プリズム層の上面で大きさの比が 100 を超える面が 1 万分の 1 を超えるとき :ref:`IY-F515 <IY-F515>` である。``cfd-check --mesh`` は、壁からの距離の帯ごとのセルの大きさと、Mach 数ごとのメッシュ、翼端の縁の細分化、近い後流の箱の結果を示す。
* ``ignisyeet cfd-gci``\ ：``size_factor`` だけが違う 3 つ以上の CFD の出力先から、格子収束指標（GCI）を求める。適用の条件 G1〜G7 を満たさない量は、その条件を示す。4 段以上では、すべての段に誤差の式を当てはめる最小二乗の不確かさも求める（:ref:`sec-cfd-gci`、:ref:`sec-cfd-gci-ls`）。
* ``ignisyeet cfd-uncertainty`` と ``dispersion.monte_carlo.aero_uncertainty = "table"``\ ：``cfd-gci`` の結果から Mach 数ごとの不確かさの表 ``aero_uncertainty.csv`` を作り、モンテカルロ解析で、法線力と軸力のばらつきと圧力中心のずれに使う。既定の ``"scalar"`` の結果は変わらない（:ref:`sec-cfd-uncertainty`、:ref:`sec-dispersion-aero-uncertainty`）。
* 対流フラックスに ``scheme = "hllc"`` を加えた。結果の精度は検証していない（:ref:`sec-cfd-int-discretization`）。
* RANS の係数表は、底面抗力の出どころとラベル（``model base (default)`` または ``CFD base: unqualified cross-check``）と、Mach 数ごとの CFD の底面の力とモデルの底面抗力の相互比較を、1 回の計算で確かめる条件とともに記録するようにした。底面抗力の既定はモデルの値のままである。
  ``rans_base = "cfd"`` の表では :ref:`IY-F548 <IY-F548>`、その表を使う飛翔では :ref:`IY-O553 <IY-O553>` を出す。近い後流を細かくする ``aero.cfd.wake_refinement`` を加えた（既定は ``false``\ 。:ref:`sec-cfd-base-check`、:ref:`sec-cfd-wake-box`）。
  Basic Finner の RANS の係数表では、セル数が約 2 割増え、迎角 0 の CFD の底面の力が最大 13 %（:math:`M=1.293`。翼端の縁のメッシュの作り直しで壁面のメッシュもわずかに違う。:ref:`sec-cfd-wake-box`）小さくなる。モデルの底面抗力との差は、箱を置いても :math:`M=1.077` で 113 % 残る。
* Basic Finner の実測と比べる規約（Table IX の 8 つの Mach 数、有効迎角、係数の定義、開発用と評価用の Mach 数の分け方）と、それで係数表と CFD の結果を採点するスクリプトを、``doc/data/validation/basic_finner/`` と ``doc/scripts/`` に加えた。
  採点は、値の元になるケースのどれかが収束していなければその値を無効とし、``alpha_mode = "mirror"`` の実行のケースの表からは、正負の迎角のケースで法線力とモーメントの奇関数の部分を作って読む（``sources.md``）。
  8 つの Mach 数は、評価用に分けたものも含めて結果を見ており、すべて開発に使ったデータである。比較は妥当性確認の性格を持つが、独立なデータでの確認ではない。採点の出力の参考の列（発ごとの当てはめの平均、迎角への依存の幅など）は実測を見たあとで読んだ値で、合否には使わない（:ref:`sec-lim-benchmark`）。
* Basic Finner の RANS の係数表（既定の設定、8 つの Mach 数、迎角 0、:math:`\pm1`、:math:`\pm2`、:math:`\pm4^\circ` の 56 ケース）を作り、そのケースの値と実測との比較を ``doc/data/validation/basic_finner/`` に加え、:ref:`sec-validation` に示した。
  比較した 32 点のうち有効な点は 19 点で、そのうち実測と 1 % 以内なのは :math:`x_{cp}` の 2 点（Mach 1.077 と 3.147）だけである。残りの 13 点は、停滞したケース（迎角 0 の 4 ケースとほかの迎角の 3 ケース）を含むので無効である。どの点も開発に使ったデータで、独立なデータでの確認ではない。
* ``ignisyeet --version`` は、バージョンとともに、ビルドしたソースのコミットを示す。
* 新しいエラーとワーニングのコードは、IY-A060〜A066、A502、IY-C138〜C146、IY-F124、F125、F514〜F516、F528〜F532、F540〜F549、IY-O034、O044〜O048、O060〜O062、O547〜O553、O560〜O563、IY-S065 である（:ref:`page-reference-error-codes`）。

v0.5.1
~~~~~~

**日付。** 2026-12-03 にリリースした。計算の結果は v0.5.0 と同じである。

* CAD のモデル（``surface = "step"``）の CFD のメッシュを、別の計算機でも使い回すようにした。
  CAD の形状を CFD の座標系に移す変換のうち 0 になるはずの成分に、計算機によって違う 1e-18 程度の誤差が残り、メッシュを使い回すかを決める値が計算機ごとに変わっていた。この誤差は 0 として比べる（:ref:`sec-cfd-resume`）。
  v0.5.0 で作ったメッシュと終わったケースも、同じ計算機でも別の計算機でも、作り直さずに使い回す。
* マニュアルに、学生ロケット団体 CORE の打上げ記録との比較の結果と限界を加えた（:ref:`sec-lim-flight-records`）。

v0.5.2
~~~~~~

**日付。** 2026-12-11 にリリースした。新しいキーを指定しないとき、軌道と係数表は v0.5.1 と同じである。

* レール終端での回転（チップオフ）を計算できるようにした。``launch.rail_buttons`` に前後のレールボタンの位置を与えると、前のボタンが離れてから後ろのボタンが離れるまで、機体が後ろのボタンを支点に回る（:ref:`sec-tip-off`）。
  結果は ``summary.json`` の ``tip_off`` に書く。空気力のない機体の閉じた解と、相対差 :math:`10^{-4}` 以内で一致する。実測とは比べていない。
* 上昇中に係数表が静的に不安定になる迎角で飛んだ飛翔を、``summary.json`` の ``unstable_angle`` に記録し、``sim`` と ``dispersion`` が警告する（:ref:`IY-O572`、:ref:`IY-O573`、:ref:`sec-lim-large-angle-ascent`）。
  これまでは、そういう飛翔も、小迎角の静安定余裕だけを見て安定と表示していた。
* 部品積み上げ法に、フィンの揚力が胴体に移る分を加えるオプション ``aero.fin_body_carryover = "slender"`` を加えた（:ref:`sec-fin-carryover`）。Mach 0.9 以下で働き、既定は ``"none"`` である。
  サンプル機体の法線力の傾きは、Euler CFD との差が 26〜29 % から 5〜9 % に縮まる。これは 1 機体での方法どうしの比較で、亜音速の実測とは比べていない。
* 新しいエラーとワーニングのコードは、IY-S082、IY-O572、IY-O573 である（:ref:`page-reference-error-codes`）。
