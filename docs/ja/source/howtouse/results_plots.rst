.. _results_plots:

*****************************************
計算結果を図にする
*****************************************

``hwave.results`` は、H-wave の計算結果から 5 種類の図を描きます:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - 関数
     - 描くもの
   * - ``plot_bands``
     - UHFk のバンド（ ``read_bands``\ ）を k 点の経路に沿って描きます。
   * - ``plot_chi_q``
     - 静的なスピン感受率または電荷感受率（ ``read_spin_charge``\ ）を、q 点の
       経路に沿って、または q メッシュの面の上に描きます。
   * - ``plot_order``
     - 磁気セルのサイト（ ``read_uhfr_order_parameters``\ 、
       ``read_uhfk_order_parameters``\ 、 ``order_parameters_from_density``\ ）を
       電荷で色分けし、スピンを矢印で描きます。
   * - ``plot_gap``
     - ペアリングギャップ（ ``read_pairing_gap``\ ）の一つの成分を k メッシュの
       面の上に描きます。
   * - ``plot_scan``
     - スキャン表（ ``scan``\ ）の列を別の列に対して描きます。

どの関数も :class:`matplotlib.figure.Figure` を返します。図は
:mod:`matplotlib.pyplot` を使わずに作られ、表示も保存もされません。図をどこに
出すかは利用者が決めます（ `描画と保存`_ を参照）。

.. contents::
   :local:
   :depth: 1

extra のインストール
====================

図には matplotlib が必要で、これは追加パッケージ群（extra） ``plot`` です:

.. code-block:: bash

   pip install "hwave[plot]"

H-wave のソースから入れる場合は ``pip install -e ".[plot]"``\ 、Poetry なら
``poetry install -E plot`` を使います。どの描画関数も、何かを描く前に
matplotlib が入っていて版が対応範囲にあることを（インポートせずに）調べ、
そうでなければ extra を入れるコマンドを添えた一つの ``ImportError`` を送出します。
``hwave.results`` の他の部分は matplotlib を必要としません。対応する版の範囲は
`追加パッケージの版`_ にあります。

描画と保存
==========

pyplot で軸を作り、 ``ax=`` に渡して、図を保存します:

.. code-block:: python

   import matplotlib
   matplotlib.use("Agg")                # 画面がないときだけ
   import matplotlib.pyplot as plt
   import hwave.results as hr

   fig, ax = plt.subplots()
   hr.plot_scan(table, "T", "lambda", ax=ax)
   fig.savefig("lambda_T.png")

``ax=None``\ （既定）では、関数は軸を一つ持つ新しい ``Figure`` を作って返します。
この図は pyplot に登録されていないので、 ``plt.show()`` では表示されません。
``fig.savefig(...)`` で保存するか、pyplot が知っている図を作る上の書き方を
使ってください。 ``ax=`` を渡すとその軸に描き、軸の属する図（軸がサブフィギュアに
あるときは根の図）を返します。カラーバーは渡した軸の横に付きます。

5 つの関数に共通の規則:

- 何かを描く前にすべての引数を調べます。エラーのときは渡した ``ax`` とその図は
  変わりません。読み込み関数の型の誤り、matplotlib の ``Axes`` でない ``ax``\ 、
  整数の引数に別の型（ ``bool`` を含む）を渡したときは ``TypeError``\ 、値の
  誤りは ``ValueError`` です。
- 描くはずの値が有限でない（NaN や無限大）ときは ``ValueError`` です。黙って
  飛ばすことはしません。
- 読み込み関数の配列は変更しません。
- 軸ラベルには表示用の単位が付きます: ``energy``\ 、 ``1/energy per cell``\ 、
  ``r.l.u.``\ （逆格子単位、2π を含まない）、 ``1/length``\ 、 ``ħ``\ 、 ``e``\ 。
  無次元量のラベルには単位が付きません。

座標
====

経路（ ``plot_bands``\ 、 ``corners=`` を渡した ``plot_chi_q``\ ）
   角（corner）はメッシュの逆格子基底での分数座標です。それぞれ 3 つの数で、
   角は 2 つ以上、どれも 1e-9 以内でメッシュ上になければなりません（そうでなければ
   ``ValueError``\ ）。角は\ *折り返さずに*\ 扱われます。任意の実数でよく、
   ``(-0.5, 0, 0)`` と ``(0.5, 0, 0)`` はどちらも使え、別の経路になります。
   各区間は、 ``q_path`` と同じく、その上のメッシュ点をすべて通ります。横軸は
   デカルト座標での経路の長さで、2π を含み、Geometry ファイルの長さの単位の逆数
   です（ラベル ``path length (1/length)``\ ）。目盛りは角の位置にあり、角の座標を
   分数で書いたもの（ ``(1/2, 0, 0)``\ ）か、 ``labels=``\ （角ごとに一つの文字列。
   数が違えば ``ValueError``\ ）がラベルになります。

UHFk の折りたたまれたメッシュ
   ``plot_bands`` のメッシュは UHFk の計算の k メッシュで、 ``SubShape`` がある
   ときは超格子の\ *折りたたまれた*\ メッシュ ``CellShape // SubShape`` です。
   その逆格子基底は超格子のものです。正方格子で ``SubShape = [2, 2, 1]`` なら、
   基底ベクトルは元の半分になります。このとき角 ``(0.5, 0, 0)`` はデカルト座標の
   点 :math:`(\pi/2a, 0)` で、元の基底では ``(0.25, 0, 0)`` です。元の格子の
   X 点 :math:`(\pi/a, 0)` は ``(1, 0, 0)`` で、Γ と等価です。 ``SubShape`` が
   なければ二つの基底は一致します。

面（ ``corners=`` なしの ``plot_chi_q``\ 、 ``plot_gap``\ ）
   メッシュの面は、最初の二つの逆格子基底ベクトルの分数座標（ラベル ``q1``\ 、
   ``q2`` または ``k1``\ 、 ``k2``\ 、単位 ``r.l.u.``\ ）で描き、0 が中央に来る
   ようにずらします。メッシュ点は ``j / L``\ 、 ``j`` は ``-(L // 2)`` から
   ``L - 1 - L // 2`` まで、つまり範囲 [−½, ½) です。各点は幅 ``1 / L`` の
   セルです。逆格子ベクトルが直交しない格子（たとえば三角格子）では、この図は
   ゆがみます。軸は基底ベクトルで、デカルト座標の軸ではありません。

``kz``
   面は ``kz`` で選びます。これは第 3 のメッシュ軸の FFT 順の添字で、
   ``kz = 0`` は座標 0、 ``kz = Lz - 1`` は ``-1/Lz`` です。 ``Lz > 1`` の
   ときはタイトルに座標が出ます（ ``q3 = -1/2``\ ）。

``plot_bands``\ : k 経路に沿ったバンド
======================================

.. code-block:: python

   hr.plot_bands(bands, corners, *, mesh_shape=None, labels=None, ax=None)

``bands`` は ``read_bands`` の ``Bands``\ 、角は折りたたまれた k メッシュの
ものです（ `座標`_ を参照）。 ``mesh_shape``\ （3 つの正の整数）は折りたたまれた
メッシュ ``CellShape // SubShape`` です。既定では ``bands.k_index`` の各列の
異なる値の数から推定します。どちらの場合も検査され、k 点がそのメッシュを
なさないときは ``ValueError`` がそう告げ、 ``mesh_shape=`` を求めます。

バンドごとに 1 本の線を描きます。各 k 点で固有値を（ ``bands.sort_index`` で）
並べるので、n 本目の線は n 番目に低い固有値です。ハミルトニアンの別のブロックの
バンドが交わるところは、交差ではなく接するように描かれます。粒子溜めが一つの
ときは化学ポテンシャルを ``μ`` という破線で描きます。mu グループの化学
ポテンシャルは描きません。ラベル: ``path length (1/length)`` と
``eigenvalue (energy)``\ 。

``k_unit`` やエネルギーが有限でないとき、描く化学ポテンシャル（粒子溜めが一つの
とき）が有限でないとき、k 点がメッシュをなさないとき、角が
メッシュ上にないとき、 ``labels`` の数が違うときは ``ValueError``\ 、
``mesh_shape`` が整数でないときは ``TypeError`` です。

``plot_chi_q``\ : 静的な感受率
==============================

.. code-block:: python

   hr.plot_chi_q(spin_charge, *, corners=None, labels=None, channel="s",
                 kz=0, ax=None)

``spin_charge`` は ``read_spin_charge`` の ``SpinCharge``\ 、 ``channel`` は
``"s"``\ （スピン）か ``"c"``\ （電荷）です。静的な合計 ``chi_s_total`` または
``chi_c_total``\ （軌道の組についての和、 ``read_spin_charge`` の規約）の実部を
描きます。ラベルは規約を角括弧で示します。例: ``Re χ_s(q, iν = 0)
[spin_up_row] (1/energy per cell)``\ 。

- ``corners`` があるとき: ``q_path`` による経路に沿って描き（角の誤りは
  ``q_path`` のエラーになります）、目盛りに ``labels`` を付けます。 ``kz`` は
  0 のままにします。
- ``corners`` がないとき: q メッシュの面 ``kz`` の上に、カラーバー付きで
  描きます。 ``labels`` は受け付けません。

``corners`` の有無によらず、静的な振動数が保存されていなければなりません
（そうでなければ ``ValueError`` "plot_chi_q needs the static frequency, which
these data do not hold"。 ``plot_chi_q`` は ``q_path`` を呼ぶ前にこれを
確かめます）。描く値が有限でないときは、何かを描く前に、その q と位置を示す
``ValueError`` になります。描くのは実部だけです。描く値の虚部の最大が実部の
最大の 1e-8 倍を超えるときは、軸に ``Im χ up to <ratio> of max |Re χ| is not
drawn`` という注記が付きます。描く実部がどこでもゼロのときは、比の代わりに
最大の絶対値を示し、 ``Re χ is zero; Im χ up to <value> is not drawn`` と
なります。

``plot_order``\ : サイト、電荷、スピン
======================================

.. code-block:: python

   hr.plot_order(order_parameters, *, ax=None)

秩序変数にはサイトの位置が必要です。 ``read_uhfk_order_parameters`` は
Geometry ファイルから位置を設定します。 ``read_uhfr_order_parameters`` と
``order_parameters_from_density`` には ``site_positions=`` が必要です
（そうでなければ ``ValueError`` "plot_order needs site positions ..."）。

サイトは ``site_positions[:, :2]``\ 、つまり格子ベクトル a1、a2 に沿った分数
座標（ラベル ``a1 (fractional)``\ 、 ``a2 (fractional)``\ 。第 3 の座標は
捨てます）に描き、電荷で色分けして、カラーバー ``charge (e)`` を付けます。
これは格子座標でデカルト座標ではないので、正方格子でなければ図はゆがみます。

*秩序の下限* は、モーメントをゼロとみなす振幅の上限で、秩序変数の
``meta["order_floor"]`` です。読み込み関数は計算の残差からこれを決め
（ :doc:`results_scan` の「秩序変数のオプション」を参照）、
``order_parameters_from_density`` は :math:`10^{-10}` を使います。どちらも引数
``order_floor`` で指定できます。

スピン（ħ 単位）は、スピン空間の一つの面の矢印として描きます。面は、サイト
についての :math:`\sum_s |S_s|` が大きい二つの成分で張ります（同じ値なら
x、y、z の順）。スピンが同一直線上にあるとき（二番目の成分がすべてのサイトで
秩序の下限以下）は、スピンの軸と巡回的に次の軸の面です。x 軸なら (S\ :sup:`x`, S\ :sup:`y`)、
y なら (S\ :sup:`y`, S\ :sup:`z`)、z なら (S\ :sup:`x`, S\ :sup:`z`) です。
面と、捨てた成分の最大値を文で示します。例:
``spins (S^x, S^z) in ħ; dropped S^y: max |S^y| = 0``\ 。矢印はすべて一つの
尺度を共有し、射影したスピンのうち最も長いものが、射影した異なるサイトの最短
距離の 0.4 倍になります（すべてのサイトが 1 点に射影されるときは 1）。すべての
:math:`|S_s|` が秩序の下限以下なら矢印は描かず、
``no spin moment (all |S| ≤ 1e-10)`` のように下限を示します。

位置、電荷、スピンが有限でないときも ``ValueError`` です。

``plot_gap``\ : k メッシュ上のペアリングギャップ
================================================

.. code-block:: python

   hr.plot_gap(gap, *, kz=0, matsubara=0, pair=None, symmetry=None,
               part="real", ax=None)

``gap`` は ``read_pairing_gap`` の ``PairingGap`` です。成分 ``gap.gap[A, B]`` を
k メッシュの面 ``kz`` の上に描き（ `座標`_ を参照）、 ``part`` が ``"real"``\ 、
``"imag"``\ 、 ``"abs"`` のときそれぞれ ``Re Δ``\ 、 ``Im Δ``\ 、 ``|Δ|`` の
カラーバーを付けます。

``pair=(A, B)``
   ギャップが複数の軌道を持つときに必要です（ ``ValueError`` "plot_gap needs
   pair=(A, B) for a gap with n = <n> orbitals ..."）。スピン軌道の計算では、
   添字は読み込み関数の\ **スピンブロック**\ 添字 ``A = spin * norb_phys +
   orb``\ （ ``gap.index_convention == "spin_block"``\ ）なので、
   ``(0, norb_phys)`` は軌道 0 の上向きと軌道 0 の下向きの組です。このとき
   タイトルは組を ``Δ_{(0,↑),(0,↓)}`` のように示し、それ以外では
   ``Δ_{0,0}`` です。

``matsubara``
   動的なギャップで描く振動数の松原整数 m です。
   :math:`\omega_m = (2m + 1)\pi T` で、既定の 0 は :math:`\omega = \pi T` です。
   保存配列の位置（その位置 0 は最も負の振動数）ではなく整数 m です。保存されて
   いない値は、保存された範囲を示す ``ValueError`` になります。静的なギャップは
   0 だけを受け付けます。タイトルには振動数が
   ``ω_m = (2m+1)πT = <value> (m = <m>)`` と出ます。

位相
   ギャップは固有ベクトルなので、ギャップ全体の大域的な位相は一つ自由です。
   ``part="real"`` と ``"imag"`` では、この位相を配列 ``gap.gap``
   の\ **全体**\ について一度だけ固定します。すべての組 (A, B)、すべての k 点、保存された
   すべての振動数に、一つの因子 :math:`\bar r / |r|` を掛けます。ここで
   :math:`r` は、配列全体を C 順に見て、絶対値が最大値の :math:`1 - 10^{-9}`
   倍以上になる最初の要素で、この要素が正の実数になります。相対許容幅 1e-9 に
   より、固有値ソルバーの雑音の程度だけ違う要素は同順位になるので、選び方は
   その雑音によりません。成分、k の面、振動数の間の相対的な符号は保たれ、
   s± ギャップの二つの軌道は逆の符号で描かれます。全体としてどちらの符号を正と
   するかは規約です（ギャップに −1 を掛けても同じ固有ベクトルです）。この二つの
   part では、ギャップ全体が有限でなければなりません（有限でない値を持つ最初の
   成分を示す ``ValueError``\ ）。 ``"abs"`` は :math:`|\Delta|` を描き、位相を
   必要としません。読み込み関数の配列は変更しません。

描かない部分
   位相を固定したあとで実数であることが確かなのは基準の要素だけで、ギャップは
   複素数のこともあります（たとえば d + id や、複素数の軌道間成分）。描く面に
   ``plot_chi_q`` と同じ規則を当てます。 ``part="real"`` では、虚部の最大が
   実部の最大の 1e-8 倍を超えるとき、軸に
   ``Im Δ up to <ratio> of max |Re Δ| is not drawn`` という注記が付きます。
   ``part="imag"`` では対称に ``Re Δ up to <ratio> of max |Im Δ| is not drawn``
   です。描く部分が面全体でゼロのとき（実数のギャップの ``part="imag"`` など）は、
   比の代わりに最大の絶対値を示し、 ``Im Δ is zero; Re Δ up to <value> is not drawn``
   となります。 ``"abs"`` には注記がありません。

``symmetry``
   同じギャップの ``GapSymmetry``\ （ ``gap_symmetry`` から）。タイトルに
   支配的な既約表現、そのラベル、重み、点群を加えます。例:
   ``B1 (d_{x²−y²}) weight 1.000, C4v``\ 。動的なギャップでは重みは保存された
   すべての振動数についてのもので、行の末尾に ``(all stored frequencies)`` が
   付きます。別のギャップの ``GapSymmetry``\ （振動数の種類が違う、または
   sources が ``gap`` のもので始まらない）は ``ValueError`` "the symmetry
   belongs to another gap" になります。

固有値ソルバーが収束しなかったギャップでは、タイトルの 1 行目の末尾に
``, not converged`` が付きます。成分がゼロまたは有限でないとき、 ``kz`` が
メッシュの外のときも ``ValueError``\ 、 ``kz``\ 、 ``matsubara``\ 、 ``pair`` が
整数でないときは ``TypeError`` です。

``plot_scan``\ : スキャン表の列
===============================

.. code-block:: python

   hr.plot_scan(table, x, y, *, ax=None)

``x`` は ``ScanTable`` の ``int`` または ``float`` の列の名前、 ``y`` はそのような
名前一つか、空でない名前のリストです。 ``y`` の名前ごとに 1 本の線を、 ``x`` と
``y`` の両方のセルがある行を通って、 ``x`` の順に（安定な並べ替えで、同じ ``x``
の行は行の順のまま）描きます。

- 欠けたセルは飛ばします。 ``int`` の列では None、 ``float`` の列では NaN です。
  スキャン表は NaN の値と欠けた値を区別できない（ :doc:`results_scan` を参照）
  ので、NaN も飛ばします。
- float として有限でない値（無限大、float に収まらない大きな整数）は
  ``ValueError`` です。
- そのような行が一つもない ``y`` の列は描かず、注記
  ``not drawn (no row has both <x> and the column): <names>`` で示します。どの
  列にも行がないときは ``ValueError`` "no row has both <x> and <names>" です。
- 深刻度 ``"error"`` の問題がある行の点には、黒い × 印（ラベル
  ``row with an error``\ ）を重ねます。
- 2 本以上の線を描くとき、または error の行に印を付けるときは凡例を
  付けます。
- 軸ラベルは列名です。 ``table.meta["builtin_columns"]`` にある組み込みの
  観測量には単位が付きます（例: ``chi_s_max (1/energy per cell)``\ ）。縦軸の
  ラベルはすべての ``y`` の名前のラベルをつないだものです。

列でない名前、 ``int`` でも ``float`` でもない列、空の ``y`` は ``ValueError``\ 、
文字列でない名前は ``TypeError`` です。

計算例
======

:doc:`results_symmetry` の 1 軌道模型の温度スキャンです。最近接ホッピング
:math:`t = 1` とサイト内 :math:`U = 2` の正方格子で、充填率 0.4、8×8 メッシュ、
松原振動数 64 個の reduced RPA のあと、静的な一重項の ``hwave_sc`` を
T = 0.25、0.30、0.35 で実行します。ファイルは H-wave のソースの
``docs/tutorial/results`` にあります。 ``geom.dat``\ 、 ``transfer.dat``\ 、
``coulombintra.dat`` と、次の二つのスクリプトです。

``make_runs.py`` は温度ごとに実行ディレクトリを作り、三つの模型ファイルの
コピーと、 ``T`` だけが違う ``input.toml`` を書いて、そこで ``hwave`` と
``hwave_sc`` を実行します（ ``--write-only`` なら入力を書くだけです）:

.. literalinclude:: ../../../tutorial/results/make_runs.py
   :language: python

``analyse.py`` は三つの計算を一つのスキャン表に読み込み、表
（ :ref:`results_export_scan` を参照）と最も低い T の計算を書き出し、その計算の
ギャップと、T に対する λ を描きます:

.. literalinclude:: ../../../tutorial/results/analyse.py
   :language: python

``docs/tutorial/results`` で:

.. code-block:: bash

   python make_runs.py
   python analyse.py

``python make_runs.py --dest DIR`` で別の場所に書いた計算は
``python analyse.py --runs DIR`` で読みます。T は float の列として読むので、
T を読めない計算はそこが NaN になり、最も低い T を選ぶときに飛ばします。T を
持つ計算が一つもなければ、スクリプトはメッセージを出して止まります。

``analyse.py`` には extra ``plot``\ （ ``pip install "hwave[plot]"``\ ）が
必要で、matplotlib がなければこのヒントを出して止まります。出力は新しい
ディレクトリ（既定は ``analysis``\ ）に書き、書き出しを上書きすることは
ありません。もう一度実行するときは、別の ``OUT_DIR``
（ ``python analyse.py OUT_DIR``\ ）を渡すか、古いディレクトリを消してください。

三つの計算（それぞれ ``hwave`` と ``hwave_sc``\ ）はノート PC で合わせて約 3 秒、
解析は 1 秒未満でした。どの計算も収束し、RPA の不安定点を越えたものはありません
（ ``chi_s_min_static`` は正で、表に ``instability`` の警告はありません）。下の
数値はスクリプトを実行したときのもので、出力を示すための例です。メッシュ
（8×8 の k 点、64 個の振動数）について収束した値ではありません:

.. list-table::
   :header-rows: 1
   :widths: 10 16 26 14 17 17

   * - T
     - ``lambda``
     - ``gap_symmetry``
     - 重み
     - ``chi_s_max``
     - ``chi_s_min_static``
   * - 0.25
     - 0.2238
     - B1（ :math:`d_{x^2-y^2}`\ ）
     - 1.000
     - 1.0124
     - 0.2698
   * - 0.30
     - 0.1749
     - B1（ :math:`d_{x^2-y^2}`\ ）
     - 1.000
     - 0.8887
     - 0.2667
   * - 0.35
     - 0.1399
     - B1（ :math:`d_{x^2-y^2}`\ ）
     - 1.000
     - 0.7908
     - 0.2618

λ は T が下がると大きくなりますが 1 よりずっと小さく、この範囲に超伝導転移は
ありません。T = 0.25 のギャップ（ ``analysis/gap.png``\ ）は k1 軸と k2 軸の間で
符号を変える :math:`d_{x^2-y^2}` の形で、タイトルは ``Δ_{0,0}`` と
``B1 (d_{x²−y²}) weight 1.000, C4v`` です。

追加パッケージの版
==================

extra ``plot``\ （ ``pip install "hwave[plot]"``\ ）が求めるもの:

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - パッケージ
     - 版
     - この範囲の理由
   * - matplotlib
     - ≥ 3.8.4、< 4
     - 図を描く。3.8.4 が numpy 2 向けにビルドされた最初の版。4.x はまだ
       分からない

上限は、pip と同じく、その版のプレリリースも除きます。
