.. _calibration:

参照値への空力の校正
====================

校正は、自分の機体の風洞、射場又は飛行の測定値を参照して、空力の係数を Mach 数の関数として補正する操作である。
モデルを参照値に適合させた結果であり、validation でも、モデルの精度の保証でもない。
同じ形状、表面状態、流れの条件と空力モデルに対する測定があり、補正量と残差を記録して用いたい場合に選ぶ。
既定では無効である。補正が小さい、又は未知の点の予測を改善しない場合には、校正が必要という根拠は弱い。

参照値と補正のファイル
----------------------

参照 CSV の列は次の通りである。先頭が ``#`` の行はコメントであり、列の順序は任意で、追加の列は無視する。

.. csv-table:: 参照 CSV
   :header: "列", "意味"
   :widths: 25 75

   mach,非負の Mach 数
   quantity,"cna（法線力傾斜、1/rad）、ca0（零迎角・無推力の軸力係数）、xcp（先端からの圧力中心）、cma（基準点まわりのモーメント傾斜、1/rad）"
   value,測定値
   sigma_rel,任意の相対 1σ。xcp のみ指定単位の絶対量
   alpha_eff_deg,表の cna の代わりに CN(α)/α を評価する迎角。省略又は零は零迎角の接線
   unit,xcp は m（省略時）又は cal。他の量は省略可。傾斜には 1/rad も指定可
   model,任意の未校正モデル値。省略時は --table の表から読む
   use,1（既定）は適合に使い、0 は適合から除外して予測だけを示す
   source,参照値の出典
   ref_point_cal,cma の基準点の先端からの距離（cal）。省略時は先端

``cna`` と ``ca0`` は参照値とモデル値の比から倍率を、``xcp`` は差から移動量を求める。
``cma`` は適合しない。同じ Mach の CNa と xcp から
:math:`C_{m\alpha}=-C_{N\alpha}(x_{cp}-x_{ref})/d` を求めて参照値と比較するだけである。
同じ Mach に複数の CNa 又は xcp があるとき、この比較には参照 CSV の最初の行を使う。
``model`` が無い行には ``--table`` が必要である。表は未校正のものを使う。
表が無い場合、cal の換算と xcp の残差表示及び Cma の比較には ``--diameter``、xcp の適合には ``--length`` もメートルで指定する。
表がある場合はその参照直径と機体長を使う。適合の対象の Mach は表の範囲内とする。

補正ファイル ``aero_calibration.csv`` は ``mach,cn_factor,ca_factor,xcp_shift,source`` の列と
``# scope:`` の適用条件からなる。法線力系、軸力系、静的な圧力中心を補正する。
ロール減衰、Magnus 項、遅れ、フィンのカントの係数は校正しない（:ref:`sec-aero-calibration`）。
補正は Mach 間を線形補間し、端より外では端の値を保持して警告する。範囲外への適用を正当化するものではない。

適合と未知の Mach の予測
------------------------

実行例は次の通りである。

.. code-block:: console

   ignisyeet calibrate reference.csv --scope "機体と測定条件" --out fitted --table aero_table.csv --model auto --uncertainty
   ignisyeet sim rocket.toml --set aero.calibration=fitted/aero_calibration.csv

``--scope`` は必須である。``--model auto`` は定数と Mach の一次式を比べ、leave-one-Mach-out（LOO）の RMS が小さい方を選ぶ。
差が丸め誤差程度なら定数を選ぶ。定数は異なる Mach が 3 点以上、一次式は 4 点以上必要である。
``--model pointwise`` は 2 点以上で各 Mach の補正を結び、必ず過適合のリスクを表示する。
同じ Mach の複数行は重み付き平均にまとめる。``--min-points`` は最小点数を増やす指定であり、減らす指定ではない。
対象の量の使用行すべてに σ があるときだけ分散の逆数を重みとする。倍率の分散は :math:`(\sigma_{rel}|value/model|)^2`、xcp の分散は単位を m に換算した絶対量の σ の二乗である。それ以外は等重みである。
適合点の無い量や最小点数に達しない量は校正せず、倍率 1、移動量 0 とする。後者には警告を出す。
補正ファイルの Mach は、校正できたすべての量の適合範囲の共通部分に限る。共通部分に Mach が 2 点未満なら出力できない。
各量の範囲と出力から除いた Mach を画面、残差の表のコメント及び JSON に記録する。

適合内誤差は、参照値を使って求めた補正をその同じ参照値で評価した残差である。
LOO は一つの Mach の行をすべて除いて補正を求め、その Mach を予測する操作を繰り返す。
誤差は予測値から参照値を引いたものとし、CNa と軸力は参照値の絶対値に対する割合、xcp は絶対距離で評価する。
LOO は適合内誤差より正直な予測の目安であるが、モデル選択にも使うため独立な試験ではない。
端の Mach の LOO では残った点の定数又は一次式をその Mach で評価する。

``aero_calibration_report.csv`` は全参照行の未校正値、補正、適合後の値、適合内誤差と LOO 誤差を示す。
xcp の値と主残差は m、追加の残差列は cal、それ以外の残差は % である。
``used`` は参照行の ``use`` を記録する。Cma はこの値によらず適合しない。
除外行の LOO は空欄であり、適合後の値は適合に使っていない予測である。Cma は比較専用である。
``aero_calibration.json`` は量ごとの点数、モデル、Mach 範囲、RMS、平均誤差、LOO の最大絶対誤差と警告を記録する。
``--json FILE`` で JSON の要約を別のパスにも書ける。JSON の CNa と軸力の残差は百分率ではなく相対値である。画面も相対値又は m を表示する。

必要性の ``need`` は、各使用行の補正（倍率は 1 からの差）の単純平均と、その平均の標準誤差を比べる目安である。
平均の絶対値が標準誤差以下なら ``not_significant``、標準誤差の 2 倍を超え、かつ LOO RMS が未校正 RMS より小さいなら ``needed``、
その他は ``marginal`` である。これは測定の系統誤差を含む検定や精度保証ではない。
5 Mach 未満、又は LOO RMS が未校正 RMS の 0.7 倍を超える場合も警告する。

``--uncertainty`` は leave-one-Mach-out の残差 RMS を一定の残差の尺度として ``aero_uncertainty.csv`` に書く。
この尺度は系統的な残差やモデル選択の影響を含み、統計的な標準偏差ではない。分散計算で 1σ の幅として用いることは利用者のモデル化の選択である。
この意味を出力ファイルと残差の表のコメント及び JSON に記録する。
法線力・軸力は相対値、xcp は m であり、局所的な不確かさではない。三つの量すべてに LOO の推定が必要である。
分散計算では ``dispersion.monte_carlo.aero_uncertainty = "table"`` とし、
``dispersion.monte_carlo.aero_uncertainty_file`` でこのファイルを指定する。
校正を選んだだけでは、既定のスカラーのばらつきは小さくならない。

Basic Finner の例
------------------

Basic Finner の直径は 0.03 m、全長は 0.3 m、モーメント基準点は先端から 5.5 cal である。
参照は風洞での振動測定から複数の適合によって求めた空力係数であり、振幅に応じた別の参照値には置き換えない。
表中の非零の probable error の百分率を重みの入力として用いるが、独立な測定の 1σ を得たという意味ではない。
RANS の無効なケースは除外する。必要な校正量と残差は次表の通りである。

.. include:: ../data/validation/basic_finner/calibration/summary.rst

.. figure:: _generated/plots/basic_finner_calibration.*
   :width: 95%

   RANS の未校正、適合後、LOO の残差。黒い交差印は適合から除いた点での予測であり、LOO の点ではない。

再現には、リポジトリのルートで次のコマンドを使う。

.. code-block:: bash

   uv run --project doc python doc/scripts/basic_finner_calibration.py
   for method in barrowman panel euler rans; do
     target/release/ignisyeet calibrate \
       doc/data/validation/basic_finner/calibration/$method/reference.csv \
       --scope "$(uv run --project doc python doc/scripts/basic_finner_calibration.py --scope "$method")" \
       --diameter 0.03 --length 0.3 --uncertainty \
       --out doc/data/validation/basic_finner/calibration/$method
   done
   uv run --project doc python doc/scripts/plot_basic_finner_calibration.py

これは一つの飛翔体に限る例であり、8 個すべての Mach が開発用データで、独立な保留データは残っていない。
参照値の滑らかな曲線のまわりの散らばり 2.4–3.2 % は、そこへの校正で示せることを制限する。
LOO は独立な validation ではなく、1 % の目標は達成していない。
参照の Mach 範囲外には外挿せず、別の形状や設定に対する精度を主張しない。
