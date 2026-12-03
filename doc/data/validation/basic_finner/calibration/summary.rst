.. csv-table:: 各手法に必要な校正（使用した Mach のみ）
   :header: "手法", "量", "モデル", "n", "未校正 RMS", "適合内 RMS", "LOO RMS", "判定"

   barrowman, cna, linear, 8, 29.376 %, 6.124 %, 7.845 %, needed
   barrowman, ca0, linear, 8, 26.983 %, 4.467 %, 6.296 %, needed
   barrowman, xcp, constant, 8, 0.116 cal, 0.116 cal, 0.132 cal, not_significant
   panel, cna, linear, 8, 25.746 %, 3.209 %, 3.781 %, needed
   panel, ca0, constant, 8, 26.054 %, 4.556 %, 5.207 %, needed
   panel, xcp, constant, 8, 0.155 cal, 0.100 cal, 0.114 cal, needed
   euler, cna, linear, 8, 7.480 %, 2.572 %, 2.980 %, needed
   euler, ca0, linear, 8, 20.410 %, 3.340 %, 4.615 %, needed
   euler, xcp, constant, 8, 0.070 cal, 0.059 cal, 0.068 cal, marginal
   rans, cna, constant, 5, 5.799 %, 1.939 %, 2.210 %, needed
   rans, ca0, linear, 4, 17.769 %, 1.637 %, 3.394 %, needed
   rans, xcp, constant, 5, 0.072 cal, 0.066 cal, 0.083 cal, not_significant
