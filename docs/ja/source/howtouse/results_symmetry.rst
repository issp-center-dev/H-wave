.. _results_symmetry:

*******************************************
ギャップの点群分解
*******************************************

``hwave.results.gap_symmetry`` は ``hwave_sc`` の計算のギャップを読み、格子の点群の
既約表現ごとの重みを返します。ギャップのうちどれだけが :math:`s` 波、
:math:`d_{x^2-y^2}` 波などであるかを示します。 ``hwave.results.decompose`` は
メモリ上のギャップに対して同じことを行います。

.. warning::

   **ハミルトニアンの対称性は検査しません。** 点群は利用者が選びます。
   ``scan`` と ``gap_symmetry`` が検査するのは、格子ベクトルと k メッシュがその
   群で不変であることだけです。群の対称性を破る Transfer や相互作用のファイル
   （たとえば一方の対角方向だけにある次近接ホッピング）も受け付けられ、その場合の
   重みはギャップだけを表し、模型の対称性を表すものではありません。どの結果でも
   ``meta["hamiltonian_symmetry"]`` は ``"not checked"`` で、 ``meta["notes"]``
   にもその旨が記されます。

.. contents::
   :local:
   :depth: 1

計算例
======

最近接ホッピング :math:`t = 1`\ 、オンサイトの :math:`U = 2` の 1 軌道の正方格子を、
:math:`T = 0.3`\ 、filling 0.4、8×8 のメッシュで reduced RPA により計算し、続けて
静的な一重項の ``hwave_sc`` を実行します。次の四つのファイルを一つのディレクトリに
置きます。

.. code-block:: text
   :caption: geom.dat

   1.0 0.0 0.0
   0.0 1.0 0.0
   0.0 0.0 1.0
   1
   0.0 0.0 0.0

.. code-block:: text
   :caption: transfer.dat

   Transfer (nearest neighbours)
   1
   4
    1 1 1 1
     -1    0    0    1    1  1.0  0.0
      0   -1    0    1    1  1.0  0.0
      0    1    0    1    1  1.0  0.0
      1    0    0    1    1  1.0  0.0

.. code-block:: text
   :caption: coulombintra.dat

   CoulombIntra
   1
   1
    1
      0    0    0    1    1  2.0  0.0

.. code-block:: toml
   :caption: input.toml

   [log]
   print_level = 0

   [mode]
   mode = "RPA"
   calc_scheme = "reduced"

   [mode.param]
   T = 0.3
   filling = 0.4
   CellShape = [8, 8, 1]
   SubShape = [1, 1, 1]
   Nmat = 64

   [file.input]
   path_to_input = "./"

   [file.input.interaction]
   path_to_input = "./"
   Geometry = "geom.dat"
   Transfer = "transfer.dat"
   CoulombIntra = "coulombintra.dat"

   [file.output]
   path_to_output = "output"
   chi0q = "chi0q"
   chiq = "chiq"

   [eliashberg]
   solver_mode = "eigenvalue"
   chi0q_mode = "load"
   pairing_type = "singlet"
   num_eigenvalues = 4

そのディレクトリで二つのプログラムを実行します（どちらも 1 秒もかかりません）::

   hwave input.toml
   hwave_sc input.toml

続いて同じディレクトリで Python から:

.. code-block:: python

   import hwave.results as hr

   hr.lattice_point_groups("input.toml")      # ('C4v',)
   sym = hr.gap_symmetry("input.toml", point_group="C4v")
   sym.dominant                               # 'B1'
   sym.labels[sym.dominant]                   # 'd_{x²−y²}'
   sym.weights["B1"]                          # 1.0 (the others are 0.0)
   sym.parity_consistent, sym.converged       # (True, True)
   sym.meta["action_basis"]                   # 'a1,a2'

最大固有値は :math:`\lambda = 0.1749` で、ギャップは純粋な :math:`d_{x^2-y^2}`
状態（C4v の B1）です。メモリ上のギャップから同じ重みを得るには:

.. code-block:: python

   import numpy as np

   pg = hr.read_pairing_gap("input.toml")
   lattice = np.loadtxt("geom.dat", max_rows=3)   # rows a1, a2, a3
   same = hr.decompose(pg.gap, mesh_shape=pg.gap.shape[2:5],
                       lattice_vectors=lattice, point_group="C4v",
                       k_fractional=pg.k_fractional)
   same.weights["B1"]                         # 1.0

表の列として得るには（ `scan の列`_ を参照）:

.. code-block:: python

   table = hr.scan(["input.toml"], point_group="C4v",
                   observables=["lambda", "gap_symmetry", "gap_symmetry_weight"])
   table.row(0)["gap_symmetry"]               # 'B1'

対象
====

- **1 軌道で、スピン軌道結合のモードでないこと。** Geometry ファイルの軌道数が 1 で、
  ``enable_spin_orbital`` を使わない計算が対象です。それ以外の計算は Geometry
  ファイルを示す ``UnsupportedLayoutError`` で拒否されます。複数の軌道を持つ
  ギャップには軌道の表現行列が必要で、それはまだ用意されていません。
- **静的・動的なギャップ**\ （ ``[eliashberg] frequency``\ ）。 ``read_pairing_gap``
  が読むとおりに読み、 ``legacy=`` はそのまま渡します。
- **群** は ``hr.POINT_GROUPS`` の ``"C4v"``\ （正方格子）と ``"C6v"``\ （三角格子）で、
  a1 と a2 の張る面内で作用します。名前は大文字小文字まで一致が必要です
  （ ``"c4v"`` は ``ValueError`` で拒否されます）。

群の選び方
==========

群は常に利用者が選びます（ ``point_group=`` に既定値はありません）。
``hr.lattice_point_groups(run)`` は、Geometry ファイルの格子ベクトルと k メッシュ
（ ``CellShape``\ ）を不変に保つ ``hr.POINT_GROUPS`` の群を挙げます。これは目安に
すぎず、ハミルトニアンは検査しません。空のタプルは、対応する群がないことを意味
します。たとえば 8×4 のメッシュ上の正方格子では ``()`` になります。

座標系と既約表現の名前
======================

群の要素は、a1 に固定した右手系の正規直交座標系で作用します:

.. math::

   \hat e_1 = \frac{a_1}{|a_1|}, \qquad
   \hat n = \frac{a_1 \times a_2}{|a_1 \times a_2|}, \qquad
   \hat e_2 = \hat n \times \hat e_1 .

回転は :math:`\hat n` のまわりの反時計回り（ :math:`\hat e_1` から
:math:`\hat e_2` の向き）です。鏡映「 :math:`\sigma(\varphi)` 」は
:math:`\hat n` と、 :math:`\hat e_1` から角度 :math:`\varphi` の面内方向とを含む
面についての鏡映です。C4v では :math:`\sigma_v` が 0° と 90°\ 、 :math:`\sigma_d` が
45° と 135° にあり、C6v では :math:`\sigma_v` が 0°\ 、60°\ 、120°\ 、
:math:`\sigma_d` が 30°\ 、90°\ 、150° にあります。以下の :math:`k_x`\ 、
:math:`k_y` は :math:`k` の :math:`\hat e_1`\ 、 :math:`\hat e_2` 方向の成分です。

C6v で :math:`\sigma_v` と呼ぶ類は、鏡映面が a1（および同じ長さの他の格子
ベクトル）を含むものです。a1 から 30° の鏡映は :math:`\sigma_d` です。文献の
表には逆に 30° の鏡映を :math:`\sigma_v` と呼ぶものもあります。二つの名前を
入れ替えると B1 と B2（ラベル f と f′\ ）が入れ替わるので、そのような表とは
これらを入れ替えて比べてください。

既約表現の名前はこの座標系に対するもので、Geometry ファイルのデカルト座標軸に
対するものではありません。同じ格子を回転または鏡映したものでも、a1 と a2 を
入れ替えたものでも（座標系がそれに従うので）、同じ名前になります。a1 が x 軸から
45° 回転したセル、たとえば a1 = (1, 1, 0)、a2 = (−1, 1, 0) では、座標系が 45°
回ります。このときデカルト座標軸に対して B1 と B2 が入れ替わります。
:math:`k_x, k_y` をデカルト成分として、ギャップ :math:`\cos 2k_x - \cos 2k_y`
（ :math:`x^2 - y^2` 型）は B2\ 、 :math:`\sin k_x \sin k_y`\ （ :math:`xy` 型）は
B1 になります。

C4v の基底関数は :math:`|a_1| = 1` の正方格子のものです。名前はギャップを面内
成分 :math:`k_x, k_y` の関数として見たものです。 :math:`N_z > 1` のメッシュでも群は
面内で作用するので、たとえば :math:`\sin k_x \sin k_z` は :math:`k \to -k` で
偶ですが E（ラベル p）になります。下のパリティの検査は名前を使いません。

.. list-table:: C4v（類 E, 2C4, C2, 2σv, 2σd）
   :header-rows: 1
   :widths: 10 30 15 45

   * - 既約表現
     - 指標
     - 名前
     - 基底関数の例
   * - A1
     - 1, 1, 1, 1, 1
     - s
     - :math:`1`, :math:`\cos k_x + \cos k_y`
   * - A2
     - 1, 1, 1, −1, −1
     - g
     - :math:`\sin k_x \sin k_y (\cos k_x - \cos k_y)`
   * - B1
     - 1, −1, 1, 1, −1
     - d_{x²−y²}
     - :math:`\cos k_x - \cos k_y`
   * - B2
     - 1, −1, 1, −1, 1
     - d_{xy}
     - :math:`\sin k_x \sin k_y`
   * - E
     - 2, 0, −2, 0, 0
     - p
     - :math:`(\sin k_x, \sin k_y)`

.. list-table:: C6v（類 E, 2C6, 2C3, C2, 3σv, 3σd）
   :header-rows: 1
   :widths: 10 30 15 45

   * - 既約表現
     - 指標
     - 名前
     - 基底関数の例（ :math:`k = 0` 付近）
   * - A1
     - 1, 1, 1, 1, 1, 1
     - s
     - :math:`1`, :math:`k_x^2 + k_y^2`
   * - A2
     - 1, 1, 1, 1, −1, −1
     - i
     - :math:`k_x k_y (3k_x^2 - k_y^2)(k_x^2 - 3k_y^2)`
   * - B1
     - 1, −1, 1, −1, 1, −1
     - f
     - :math:`k_x (k_x^2 - 3k_y^2)`
   * - B2
     - 1, −1, 1, −1, −1, 1
     - f′
     - :math:`k_y (3k_x^2 - k_y^2)`
   * - E1
     - 2, 1, −1, −2, 0, 0
     - p
     - :math:`(k_x, k_y)`
   * - E2
     - 2, −1, −1, 2, 0, 0
     - d
     - :math:`(k_x^2 - k_y^2, 2k_x k_y)`

``GapSymmetry.labels`` は表示用に表の名前を持ちます。 ``dominant`` と ``weights``
のキーは既約表現名（ ``"B1"``\ ）です。

格子とメッシュの検査
====================

a1、a2、a3 を列とする行列を :math:`A`\ 、デカルト座標での群の要素を :math:`R` と
すると、要素の格子への作用は :math:`D = A^{-1} R A` です。これは ``lattice_tol``
（既定値 1e-6、無次元）以内で整数行列で、行列式が ±1 でなければなりません。6 桁で
書かれた Geometry ファイルは三角格子で約 5e-7 ずれますが、受け付けられます。
見つかった最大のずれは ``meta["lattice_deviation"]`` です。 ``lattice_tol`` は
1e-3 以下でなければならず、それより大きい値は ``ValueError`` になります。これより
緩い許容値では、たとえば一方向に 5 % 長い長方形を C4v として受け付けてしまうから
です。見つかったずれは ``meta`` に報告され、それ以上の上限はありません。a1 と
a2 が平行でないこと、格子ベクトルが特異でないことの検査は単位ベクトルで行うので、
Geometry ファイルの長さの単位によりません。k メッシュはそれ自身に
写らなければなりません。 :math:`M = (D^{-1})^T` として、どの軸の組でも
:math:`M_{ab} N_a / N_b` が整数である必要があり、C4v では :math:`N_x = N_y` が
必要です。

1 層のメッシュ（ :math:`N_z = 1` の ``CellShape``\ ）では :math:`D` の面内の 2×2
ブロックだけを検査して使い、 ``meta["action_basis"]`` は ``"a1,a2"`` です。
このとき傾いた a3（たとえば a3 = (1, 0, 1)）は影響しません。メッシュは第 3 の
逆格子ベクトル方向の成分を持たないからです。 :math:`N_z > 1` では 3×3 の作用全体
を使い（ ``"a1,a2,a3"``\ ）、傾いた a3 によってメッシュが不変でなくなることが
あります。

拒否のメッセージは該当する要素（たとえば ``C4(90°)``\ ）を示し、 ``gap_symmetry``
からは ``UnsupportedLayoutError`` として返ります。群の対称性を持たない格子は
Geometry ファイルを、不変でないメッシュは入力ファイルを示します。 ``hint`` には、
当てはまる対応群があればそれを挙げます。

重み
====

射影演算子
:math:`P_\Gamma = (d_\Gamma/|G|) \sum_g \chi_\Gamma(g)\, O_g`\ （メッシュ上で
:math:`(O_g \Delta)(k) = \Delta(g^{-1}k)`\ ）を用いて、既約表現 :math:`\Gamma` の
重みは

.. math::

   w_\Gamma = \frac{\sum |P_\Gamma \Delta|^2}{\sum |\Delta|^2}

です。和は k について（動的なギャップでは振動数についても）とります。重みは群の
表の順に並びます。

- **完全性。** 重みの和は 1 です。 ``completeness_residual``
  （ :math:`|1 - \sum_\Gamma w_\Gamma|`\ ）は 1e-10 以下です。
- **同点の規則。** ``dominant`` は重みが最大の既約表現です。最大値から 1e-12
  以内の重みが複数あるときは、そのうち表の順で最初のものが ``dominant`` になり、
  ``tied_irreps`` が残りを挙げ、 ``meta["notes"]`` にもその旨が記されます。
- **パリティ。** ``parity_consistent`` は、ギャップをスピンのパリティと直接、
  つまりメッシュ上で :math:`\Delta(k)` を :math:`\Delta(-k)`\ （すべての k 軸で
  :math:`-k` をメッシュに戻したもの）と比べます。点群は使いません。一重項の
  ギャップでは :math:`k \to -k` で奇の部分の重みが全体の 1e-8 未満、三重項では
  偶の部分が 1e-8 未満でなければなりません。1 層のメッシュでは :math:`k \to -k`
  は面内の C2 なので、奇の部分は C2 で奇の既約表現（C4v の E、C6v の B1、B2、
  E1）の重みです。 :math:`N_z > 1` のメッシュではそうではありません。
  :math:`\sin k_x \sin k_z` は E で :math:`k \to -k` で偶（一重項として整合）、
  :math:`\sin k_z` は A1 で奇（三重項として整合）です。一重項・三重項以外のペアリングの型と、
  ``sector_selection`` が ``"channel"`` でない動的なギャップでは None で、
  ``meta["parity_note"]`` が付きます。
- **収束。** ``converged`` はギャップのものです。収束していないギャップは、チャネルの
  固有ベクトルであるとは確認されていません（固有値の得られなかったべき乗反復のギャップ、
  または動的ソルバーでチャネルに属すると確認できなかった状態）。その注記が ``meta["notes"]`` にあります。
- ``sources`` はギャップのファイル、続いて Geometry ファイルを挙げます。

動的なギャップ
==============

動的なギャップは振動数の軸を持ちます。重みは保存されたすべての振動数について
等しい重みで和をとります。 ``hwave_sc`` はギャップを一様なフェルミオンの格子点
:math:`\omega_n = (2n + 1 - N_\mathrm{mat})\pi T`\ 、
:math:`n = 0, \ldots, N_\mathrm{mat} - 1` の上に保存し、 ``read_pairing_gap`` は
保存された振動数がこの格子点と一致することを確かめます。
``matsubara_basis = "ir"`` で計算したギャップも、IR 展開から評価して同じ一様な
格子点の上に保存されます。したがって和は :math:`N_\mathrm{mat}` 個の一様な振動数
についてとられ、IR のサンプリング振動数についてとられることはありません。

一つの振動数での重みを得るには、その断面を分解します:

.. code-block:: python

   pg = hr.read_pairing_gap("input.toml")     # a dynamic run
   lattice = np.loadtxt("geom.dat", max_rows=3)
   per_frequency = [
       hr.decompose(pg.gap[..., i:i + 1], mesh_shape=pg.gap.shape[2:5],
                    lattice_vectors=lattice, point_group="C4v",
                    k_fractional=pg.k_fractional).weights
       for i in range(pg.gap.shape[-1])]

断面 ``i`` の振動数は ``pg.freq.values[i]`` です。いたるところ 0 の断面は拒否
されます（ ``ValueError``\ ）。

メモリ上のギャップ
==================

``decompose(gap, *, mesh_shape, lattice_vectors, point_group, k_fractional,
lattice_tol=1e-6)`` は ``read_pairing_gap`` が返す形のギャップを受け取ります:
``(1, 1, Nx, Ny, Nz)``\ （静的）または ``(1, 1, Nx, Ny, Nz, nω)``\ （動的）。
メッシュの位置 ``i`` は k 点 :math:`k = \sum_a (i_a/N_a) b_a` です。k の順序は
出力したプログラムの順序です:

- ``k_fractional`` は必須です。三つの軸のそれぞれが 1 を法として 1e-12 以内で
  ``arange(N)/N`` に等しくなければならず、そうでなければ ``ValueError`` がその軸を
  示します。 ``pg.k_fractional`` を渡してください。
- ギャップを並べ替えることはしません。 ``fftshift`` したものなど別の順序の
  ギャップは、解釈し直さずに拒否します。
- ``parity_consistent`` と ``converged`` は None、 ``sources`` は空です。これらには
  計算そのものが必要です。

分解では要素ごと（C4v で 8、C6v で 12）にギャップの並べ替えたコピーを一つずつ
保持し、それぞれ 16·Nx·Ny·Nz·nω バイトです。2048 振動数の 64×64 の動的な
ギャップでは約 1.8 GB が必要です。

scan の列
=========

``scan`` には、行ごとに ``gap_symmetry`` を一度呼ぶ二つの列があります:

.. list-table::
   :header-rows: 1
   :widths: 25 10 65

   * - 名前
     - 型
     - 値
   * - ``gap_symmetry``
     - str
     - ``dominant``\ 。既約表現名（ ``"B1"``\ ）。
   * - ``gap_symmetry_weight``
     - float
     - ``weights[dominant]``\ 。

- これらは ``hr.DEFAULT_OBSERVABLES`` に含まれません。名前で要求し、
  ``point_group=``\ （ ``"C4v"`` または ``"C6v"``\ ）を指定してください。
  ``point_group=`` はこれらの少なくとも一方と一緒のときだけ受け付けられ、重みだけの
  要求も有効です。 ``point_group`` の不足や余分、未知の群は、どの計算も開く前に
  ``ValueError`` になります。
- ``scan`` の ``lattice_tol=`` は ``gap_symmetry`` に渡されます（既定値 1e-6、
  1e-3 以下）。桁数の少ない Geometry ファイルに使います。 ``point_group=`` と
  同じく、これらの列の少なくとも一方と一緒のときだけ受け付けられ、不正な値は
  どの計算も開く前に ``ValueError`` になります。
- ``table.meta["point_group"]`` に群が記録されます（指定がなければ None）。
  ``table.meta["lattice_tol"]`` には使った許容値が記録されます（これらの列が
  なければ None）。
- ``lambda`` と同じく、入力にトップレベルの ``[eliashberg]`` テーブル（大文字小文字
  まで一致）がある計算で定義されます。それ以外の行は ``undefined`` に入ります。
  入力ファイルなしで開いた計算では ``needs_input`` の info になります。
- ``gap_symmetry`` の拒否（2 軌道、スピン軌道結合のモード、対称性を持たない格子や
  メッシュ）は、両方の列を挙げる一つの ``error`` になります。ギャップのファイルが
  なければ ``missing_output`` の警告です。 ``strict=True`` では例外が送出されます。
- 収束していないギャップは値を残し、要求されたギャップの列に ``not_converged`` の
  警告を付けます。FLEX モードの入力では ``hwave_sc`` がその FLEX 計算自身の最後の
  反復を使うので、ギャップの列も SCF の警告の対象になります（ :doc:`results_scan`
  を参照）。
- ``scan`` の ``legacy=`` は ``gap_symmetry`` に渡されます。

エラー
======

``gap_symmetry`` は、 ``hr.POINT_GROUPS`` にない ``point_group`` と不正な
``lattice_tol`` に対して、ファイルを読む前に ``ValueError`` を送出します。その後は
次の順です:

#. 入力ファイルの読み込みのエラー。
#. Geometry ファイル（ないとき ``MissingOutputError``\ ）と k メッシュ
   （ ``CellShape``\ 、 ``SubShape``\ : ``UnsupportedLayoutError``\ ）。
#. スピン軌道結合のモードの計算、または 2 軌道以上の計算に対する、Geometry
   ファイルを示す ``UnsupportedLayoutError``\ 。
#. ``read_pairing_gap`` のエラー。
#. 分解に対する ``UnsupportedLayoutError``\ : 有限でない、特異な、または a1 と a2
   が平行な格子ベクトル、あるいは群の対称性を持たない格子（Geometry ファイル）、
   群がそれ自身に写さないメッシュ（入力ファイル）、いたるところ 0 のギャップや
   配列の約束を破るギャップ（ギャップのファイル）。

``decompose`` はこれらすべてに対して ``ValueError`` を送出します。
