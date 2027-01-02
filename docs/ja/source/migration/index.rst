.. _migration_v2:

*******************************************
バージョン 1.0 から 2.0 への移行
*******************************************

この章は、H-wave v1.0.0 または v1.0.1 の入力ファイル、スクリプト、計算結果をお持ちの方に向けたものです。同じ入力でも値が変わる量があります。その一部は v1.0 の値が誤っていたもので、計算をやり直す必要があります。

確認が必要な計算
================

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - 使った機能
     - 変わる点
   * - :math:`T > 0`\ の UHFr、UHFk
     - 全エネルギーとバンドエネルギーの意味 (:ref:`migration_v2_uhf`)
   * - UHFk の\ ``Ising``
     - 同じファイルに対する相互作用の強さが 4 倍
   * - UHFk で、異なる軌道間のサイト間相互作用と複素ホッピングを併用
     - 相互作用エネルギー
   * - 副格子を使った UHFk の\ ``green.npz``
     - ``green``\ 配列
   * - UHFk の\ ``onebodyg``\ 、\ ``initial_uhf``
     - 古い\ ``greenone.dat``\ は作り直しが必要
   * - UHFr の\ ``InterAll``
     - :math:`j = k`\ かつ\ :math:`i \neq l`\ の項
   * - 2 軌道以上で軌道間相互作用がある RPA
     - ``calc_scheme = "auto"``\ が選ぶ方式、\ ``chiq``\ の形、\ ``general``\ 方式での値 (:ref:`migration_v2_rpa_auto`)
   * - ``matsubara_frequency``\ を指定していない RPA
     - ``chi0q``\ と\ ``chiq``\ はゼロ振動数だけを出力
   * - 空間反転対称性のない模型、または\ ``SubShape``\ が 1 より大きい RPA
     - 波数の符号、およびサイト間相互作用の\ ``chiq``
   * - ``enable_spin_orbital``\ を使った RPA
     - **入力ファイルの変換が必要** (:ref:`migration_v2_so`)
   * - ``coeff_tail``\ または\ ``green_init``\ を使った RPA
     - ``chi0q``\ と\ ``chiq``

「副格子を使う」とは、\ ``SubShape``\ がいずれかの方向で 1 より大きいことを指します。\ ``SubShape``\ を\ **書いていない**\ 入力もこれに当たります。省略すると\ ``CellShape``\ と同じ値になるためです。副格子を使わない場合は\ ``SubShape = [1, 1, 1]``\ と書いてください。

動作環境
========

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * -
     - v1.0.1
     - v2.0.0
   * - Python
     - 3.7 以上
     - **3.10 以上**
   * - NumPy
     - 1.14 以上、2 未満
     - **1.26 以上、3 未満**
   * - SciPy
     - 1.7 以上
     - **1.11 以上**
   * - threadpoolctl
     - 不使用
     - 3.1 以上 (自動でインストールされます)

Python 3.9 以下では、\ ``pip``\ は v1.0.1 をインストールし続けます。先に Python 3.10 以上の環境を作ってください。既存の環境では\ ``pip install --upgrade hwave``\ で更新できます。追加のパッケージは、\ ``pip install "hwave[ir]"`` (IR 基底)、\ ``"hwave[export]"`` (NetCDF 出力)、\ ``"hwave[plot]"`` (図の作成) でインストールできます。

.. _migration_v2_uhf:

UHFr と UHFk
============

**有限温度のエネルギー**
``Energy_Total``\ と\ ``Energy_Band`` (UHFr では\ ``Energy_total``\ と\ ``Energy_band``) は内部エネルギーになりました。v1.0 はこの名前で自由エネルギーを出力していました。その値は\ ``FreeEnergy_Total``\ と\ ``FreeEnergy_Band`` (UHFr では\ ``FreeEnergy_total``\ と\ ``FreeEnergy_band``) に出力されます。v1.0 と比べるときはこちらを使ってください。\ :math:`T = 0`\ では 2 つの定義は一致します。

**energy.dat の行の追加**
自由エネルギー、\ ``Sx``\ 、\ ``Sy``\ 、\ ``ChemicalPotential``\ の行が増えました。上向きと下向きのスピンなど、系の部分ごとに化学ポテンシャルを決める場合は、部分ごとに\ ``ChemicalPotential_...``\ の行が出力されます。行番号ではなく名前で読み取ってください。

**UHFk の Ising 相互作用**
RPA と同じ\ :math:`J (n_\uparrow - n_\downarrow)(n_\uparrow - n_\downarrow)`\ になりました。v1.0 は\ :math:`S^z = (n_\uparrow - n_\downarrow)/2`\ を使っていました。以前の結果を再現するには係数を 4 で割ってください。UHFr の定義は変わりません。

**UHFk の相互作用エネルギー**
異なる軌道間のサイト間\ ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Exchange``\ 、\ ``PairHop``\ のエネルギーは、ホッピングが複素数のときに誤っていました。グリーン関数は正しい値でした。

**副格子を使った UHFk の green 配列**
v1.0 の\ ``green.npz``\ の\ ``green``\ 配列は誤っていました。エネルギーと\ ``green_sublattice``\ 配列は正しい値でした。\ ``green``\ 配列を RPA の\ ``green_init``\ などに使った場合は、ファイルを作り直してください。

**UHFk の onebodyg と initial_uhf**
v1.0.1 では、NumPy 1.24 以上でどちらもエラーで停止していました。現在は動作します。一部の状態では\ ``greenone.dat``\ の内容が変わりましたが、ファイルに版の印はありません。v1.0 のファイルを\ ``initial_uhf``\ で読み込まず、作り直してください。対象となる要素は :ref:`greenone.dat についての注意 <uhfk-greenone-migration>` を参照してください。

**UHFk の enable_spin_orbital**
v1.0.1 では、相互作用のある模型で配列の添字エラーにより停止していました。現在は動作します。入力の規約は\ :ref:`migration_v2_so`\ と同じです。

**UHFr の InterAll**
項\ :math:`c^\dagger_i c_j c^\dagger_k c_l` (各添字はサイトとスピンの組) のうち\ :math:`j = k`\ かつ\ :math:`i \neq l`\ のもので、v1.0 では一体部分が誤った要素に加えられていました。この項を使った計算はやり直してください。

.. _migration_v2_rpa:

RPA
===

.. _migration_v2_rpa_auto:

計算方式と配列の形
------------------

既定の\ ``calc_scheme = "auto"``\ は、次の場合に\ ``general``\ を選ぶようになりました。

- ``Exchange``\ 、\ ``PairHop``\ 、\ ``calc_type = "ring+ladder"``\ のいずれかを使う場合は、常に選びます。
- ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``\ 、\ ``PairLift``\ 、\ ``Coulomb``\ では、軌道が混成しうる場合だけ選びます。異なる軌道間の\ ``Transfer``\ の行がある場合、0 でない\ ``Extern``\ の外場がある場合、\ ``trans_mod``\ または\ ``green_init``\ を与えた場合がこれに当たります。

``CoulombIntra``\ だけの場合など、その他の場合は\ ``reduced``\ を選びます。\ ``general``\ は与えた相互作用に対して厳密ですが、計算時間とメモリが増え、配列の軸も増えます。軌道の数を\ :math:`N_\text{orb}` (表では\ ``norb``)、\ :math:`n = 2 N_\text{orb}`\ として、\ ``chiq``\ の形は次のとおりです。

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - v1.0.1
     - v2.0.0
   * - ``PairHop``\ 。軌道が混成する場合の\ ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``
     - ``reduced``: ``(nfreq, nq, n, n)``
     - ``general``: ``(nfreq, nq, n, n, n, n)``
   * - ``Exchange``\ 。軌道が混成する場合の\ ``PairLift``
     - ``squashed``: ``(nfreq, nq, 2, 2, norb, 2, 2, norb)``
     - ``general``: ``(nfreq, nq, n, n, n, n)``
   * - 軌道が混成しない場合の\ ``PairLift``
     - ``squashed``: ``(nfreq, nq, 2, 2, norb, 2, 2, norb)``
     - ``reduced``: ``(nfreq, nq, n, n)``

1 行目の配列を読むスクリプトは、次のどちらかの方法で対応できます。

- ``[mode]``\ に\ ``calc_scheme = "reduced"``\ を書きます。以下で説明する修正を除いて、v1.0.1 と同じ配列になります。軌道が混成する場合は近似であり、警告が表示されます。
- ``auto``\ のまま、新しい配列から密度成分を取り出します。

  .. code-block:: python

     import numpy as np

     data = np.load("output/chiq.npz")
     chiq = data["chiq"]
     if chiq.ndim == 6:                       # general 方式
         chiq = np.einsum("kqaabb->kqab", chiq)

使われた方式は\ ``calc_scheme``\ として、選ばれた理由は\ ``scheme_resolution``\ としてファイルに記録されます。詳しくは :ref:`calc_scheme の説明 <rpa_calc_scheme_auto>` を参照してください。\ ``calc_scheme = "squashed"``\ は廃止しました。その 8 軸の配列を読むスクリプトについては :ref:`chiq の出力の説明 <subsec:chiq_rpa>` を参照してください。

また、v1.0.1 の\ ``general``\ 方式では、同一サイトの軌道間相互作用 (``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``\ 、\ ``Exchange``\ 、および係数が複素数の\ ``PairHop``) の一部の成分が抜けていました。該当する計算はやり直してください。

振動数
------

``matsubara_frequency``\ の既定値が\ ``"all"``\ から\ ``"center"``\ に変わりました。この既定値は\ ``chi0q``\ をその計算の中で求める場合のものです。\ ``chi0q_init``\ で読み込んだ\ ``chi0q``\ では、ファイルにある振動数を使います。\ ``chi0q``\ と\ ``chiq``\ の振動数の軸は残り、長さが 1 になります。値は以前と同じです。すべての振動数を出力するには、\ ``[mode.param]``\ に\ ``matsubara_frequency = "all"``\ を書いてください。静的成分を\ ``chiq[Nmat//2]``\ で読むスクリプトは、位置を\ ``freq_index``\ から求める必要があります。

.. code-block:: python

   data = np.load("output/chiq.npz")
   nmat = int(data["nmat"])       # v1.0 のファイルにはないので [mode.param] の Nmat を使う
   i0 = list(data["freq_index"]).index(nmat // 2)
   chi_static = data["chiq"][i0]

上向きと下向きのバンドが異なり、互いに混ざらない場合、\ ``chi0q``\ の先頭にはスピンの軸が加わります。このとき振動数は 2 番目の軸です。

波数の符号とサイト間相互作用
----------------------------

- フーリエ変換はすべて\ :math:`e^{+i\mathbf{k}\cdot\mathbf{R}}`\ になりました。空間反転対称性のない模型と\ ``1 < SubShape < CellShape``\ の場合は、\ :math:`\mathbf{q}`\ と\ :math:`-\mathbf{q}`\ の表示が入れ替わります。\ :math:`\mathbf{q}`\ での\ ``chi0q``\ は、v1.0 の\ :math:`-\mathbf{q}`\ での値です。\ ``chiq``\ も、次の項目に当たる誤った値でない限り同じです。新しいファイルには\ ``momentum_convention = "e_plus_ikR"``\ が記録されます。v1.0 の\ ``chi0q``\ ファイルのうち\ :math:`\mathbf{q}`\ と\ :math:`-\mathbf{q}`\ で値が相対的に\ :math:`10^{-8}`\ を超えて異なるものは、入力として受け付けません。計算し直してください。
- :math:`\mathbf{R} \to -\mathbf{R}`\ について対称でない、つまり\ :math:`X_{ab}(\mathbf{R}) \neq X_{ab}(-\mathbf{R})`\ であるサイト間相互作用では、v1.0 の\ ``chiq``\ は誤っていました。異なる軌道間のボンドは通常これに当たり、複素数のサイト間\ ``PairHop``\ は 1 軌道でも当たります (:ref:`相互作用ファイルの規約 <uhfk_interaction_orientation>`)。\ ``1 < SubShape < CellShape``\ でのサイト間相互作用でも誤っていました。計算をやり直してください。相互作用ファイルの変更は不要です。
- 長さ 2 の格子に\ :math:`R = +1`\ と\ :math:`R = -1`\ の両方のホッピングがある場合、v1.0 は片方の行だけを使っていました。

その他の変更
------------

- ``coeff_tail``\ が 0 以外のとき、\ ``chi0q``\ と\ ``chiq``\ が変わります。補正に\ :math:`\tau = 0`\ の端点を含めるようになったためです。
- ``green_init``\ を使うと、バンドは\ ``flag_fock = true``\ の UHFk と同じく、ホッピングにすべての相互作用のハートリー項とフォック項を加えたものになります。v1.0 はフォック項を含めていませんでした。UHFk で\ ``flag_fock = false``\ を使った場合は、代わりにその\ ``trans_mod``\ を使ってください。\ ``trans_mod``\ を与えると\ ``green_init``\ は使われません。

.. _migration_v2_so:

スピン軌道モードの入力 (``enable_spin_orbital``)
================================================

.. warning::

   **Transfer ファイル**\ の軌道番号の付け方が変わりました。2 軌道以上の v1.0 のファイルを新しい\ ``geom.dat``\ と組み合わせると、\ **エラーも警告も出ずに**\ 読み込まれ、別の模型として計算されます。\ ``geom.dat``\ も変えていない場合、\ ``Norbit``\ が奇数ならエラーで停止しますが、偶数なら半分の数の軌道として扱われます。使う前に必ず\ **両方の**\ ファイルを変換してください。

物理的な軌道の数を\ :math:`N` (:math:`\alpha = 0, \dots, N-1`)、スピンを\ :math:`s` (0: 上向き、1: 下向き) とします。

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - v1.0
     - v2.0.0
   * - Transfer ファイルの軌道番号 (1 始まり)
     - :math:`\alpha + N s + 1` (上向きをすべて並べた後に下向き)
     - :math:`2\alpha + s + 1` (上向きと下向きを交互)
   * - ``geom.dat``\ の\ ``Norbit``
     - :math:`N`
     - :math:`2N`
   * - 相互作用ファイルの軌道番号
     - :math:`1, \dots, N`
     - :math:`1, \dots, N` (変更なし)
   * - ``chi0q``\ と\ ``chiq``\ の添字の順序
     - :math:`\alpha + N s`
     - :math:`\alpha + N s` (変更なし)

2 軌道の場合、古い Transfer ファイルの番号 1, 2, 3, 4 は 1, 3, 2, 4 になります。次のスクリプトで Transfer ファイルを変換できます。変換済みのファイルは判別できないため、1 つのファイルに 1 回だけ使ってください。\ ``geom.dat``\ では\ ``Norbit``\ を 2 倍にし、各軌道の座標の行を 2 回続けて書いてください (2 軌道なら\ :math:`r_1, r_1, r_2, r_2`)。

.. code-block:: python

   # convert_transfer.py: python convert_transfer.py N old.dat new.dat
   import sys

   n = int(sys.argv[1])                       # 物理的な軌道の数

   def new_index(i):
       if not 1 <= int(i) <= 2 * n:
           sys.exit("orbital index {} is outside 1..{}".format(i, 2 * n))
       spin, orb = divmod(int(i) - 1, n)
       return 2 * orb + spin + 1

   with open(sys.argv[2]) as f:
       lines = f.read().splitlines()
   nr = int(lines[2])                         # R 点の数
   head = 3 + (nr + 14) // 15                 # 縮重度 (1 行に 15 個)
   out = [lines[0], str(2 * n)] + lines[2:head]
   for line in lines[head:]:
       if not line.split():                   # H-wave はここで読み終える
           break
       rx, ry, rz, a, b, *value = line.split()
       out.append(" ".join([rx, ry, rz, str(new_index(a)), str(new_index(b)), *value]))
   with open(sys.argv[3], "w") as f:
       f.write("\n".join(out) + "\n")

このモードでは、v1.0 の\ ``chi0q``\ ファイルは\ ``chi0q_init``\ として受け付けません。計算し直してください。

``chiq``\ の値も変わります。スピン反転に働く交換部分が相互作用に含まれるようになったためです。\ ``[mode.param]``\ に\ ``spinful_vertex_exchange = false``\ を書くと、v1.0 と同じようにこの部分を除きます。ハミルトニアンがスピンを混ぜる場合、この設定は\ ``calc_type = "ring"``\ でだけ使えます。また、ハミルトニアンがスピンを混ぜない場合、v1.0 は\ ``general``\ 方式の\ ``chiq``\ のスピン反転成分に 0 を書いていました。現在は計算した値を出力します。

.. _migration_v2_refused:

エラーになる入力
================

次の入力は v1.0 では実行できましたが、現在はエラーで停止します。

- サイト間または軌道間の相互作用の行\ :math:`(\mathbf{R}, a, b)`\ に対して、複素共役の値をもつ行\ :math:`(-\mathbf{R}, b, a)`\ がないもの (UHFk と RPA)。足りない行を追加してください。
- :math:`\mathbf{R} = 0`\ で同じ軌道どうしの、0 でない\ ``CoulombInter``\ 。\ ``CoulombIntra``\ を使い、値の半分をオンサイトエネルギーに加えてください。
- サイト間または異なる軌道間の\ ``CoulombIntra``\ 。
- ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``\ 、\ ``Exchange``\ 、\ ``PairLift``\ 、および軌道間の\ ``Coulomb``\ の複素数の係数。UHFk、\ ``enable_spin_orbital``\ を使う RPA、\ ``green_init``\ を使う RPA が対象です。虚部が\ :math:`|\mathrm{Im}\, v| \le 10^{-10} + 10^{-8} |v|`\ なら受け付けます。
- NaN または無限大の係数。
- ``calc_scheme = "squashed"``\ 。\ ``"reduced"``\ か\ ``"general"``\ を使ってください。
- ``[mode.param]``\ に書いた\ ``mode``\ 、\ ``calc_scheme``\ 、\ ``calc_type``\ 、\ ``enable_spin_orbital``\ 、\ ``flag_fock``\ 。\ ``[mode]``\ に移してください。v1.0 では無視されていました。
- 入力の未知のセクションとキー、および誤ったセクションに書いたキー。v1.0 ではその大部分が無視されていました。名前が\ ``x-``\ で始まる最上位のセクションは読まれないので、自分用のメモに使えます。
- ``T``\ と\ ``t``\ のように、大文字・小文字を変えて二度書いたセクションまたはキー。
- ``hwave``\ の選んだモードのキーや\ ``hwave_sc``\ のキーの値で、型が違うものや範囲の外にあるもの。計算で使われない値も対象です。たとえば、\ ``T = "0.1"``\ のように引用符で囲んだ数、\ ``gpu = "maybe"``\ のような未知の語、\ ``Nmat = 0``\ です。整数は引き続き\ ``8.0``\ と書けます。
- 行末のコメントなど、相互作用ファイルの余分な列。
- 模型の範囲外の軌道番号、ヘッダーの軌道数の誤り、エルミートでない表のいずれかを含む\ ``Extern``\ ファイル。
- ``[file.output]``\ の 2 つの出力名が同じファイルを指すもの。v1.0 では先の出力が後の出力で上書きされていました。
- UHFk の未知の\ ``initial_mode`` (``"random"``\ の綴り間違いなど)。v1.0 では、代わりにすべて 0 のグリーン関数から計算を始めていました。
- ``2Sz``\ を固定した計算での、整数でない電子数 (UHFr と UHFk)。\ ``2Sz``\ を固定しなければ、\ :math:`T > 0`\ では引き続き使えます。
- 格子に収まらない\ ``Ncond``\ または\ ``2Sz`` (UHFr と UHFk)。v1.0 でも多くの場合は停止しましたが、意味のないエネルギーを出力することもありました。

v1.0 の\ ``export_hamiltonian``\ が出力したファイルは、軌道番号が 0 から始まっているため、v1.0 でも現在の版でも入力として使えません。現在の版で出力し直してください。

また、\ ``hwave``\ は未知の\ ``mode``\ に対して終了コード 1 を返します。v1.0 は 0 を返していました。

セクションとキーの名前は、大文字・小文字を区別せずに読むようになりました。このため、v1.0 では大文字・小文字の違いで無視されていたキーの一部が効くようになります。たとえば、\ ``[file.output]``\ の\ ``Energy``\ や、UHFk の\ ``[file.input]``\ の\ ``Initial``\ です。

.. _migration_v2_limits:

FLEX と超伝導計算の制約
=======================

FLEX (``mode = "FLEX"``)、線形化 Eliashberg 方程式を解く\ ``hwave_sc``\ 、温度掃引の\ ``hwave_tsweep``\ は 2.0 で加わりました。結果を使う前に、次の制約を確認してください。

**近似**

- FLEX は常磁性金属を記述します。秩序状態とモット転移は扱えず、Aslamazov--Larkin 型と Maki--Thompson 型のバーテックス補正も含みません (:ref:`flex_scope`)。
- 磁気または電荷の不安定性の近くでは、自己無撞着計算が止まったり、初期値に依存する解に達したりすることがあります。計算の収束の記録を確認し、\ :ref:`flex_near_instability`\ を参照してください。
- Eliashberg 方程式は線形化されています。得られるのはペアリングの固有値\ :math:`\lambda`\ と転移点でのギャップの形で、\ :math:`T_c`\ 以下のギャップの大きさは得られません。使えるのは、出力で収束と記録された固有値だけです (:ref:`sc_eigen_convergence`)。

**相互作用と計算方式**

- ``calc_scheme = "reduced"``\ の FLEX は\ ``Exchange``\ と\ ``PairHop``\ を受け付けず、その他の軌道間相互作用に対しては近似になります。\ ``auto``\ はこれらの場合に\ ``general``\ を選びます。
- サイト間相互作用の交換型の寄与は、ボンド分解チャネルを使った場合だけ含まれます (FLEX では\ ``longitudinal_bond_channels``\ 、\ ``hwave_sc``\ では\ ``bond_channels``\ 。\ :ref:`sc_bond_channels_static`)。

**振動数に依存するギャップ**

- ``frequency = "dynamic"``\ には FLEX の出力ファイルが必要です。スピン軌道モードでは、\ ``chi0q_mode = "calc"``\ とすれば FLEX の出力なしで計算できます。

**スピン軌道モード**

- FLEX には\ ``calc_scheme = "general"``\ と\ ``flex_hartree_fock = true``\ が必要です (:ref:`flex_spin_orbital`)。
- サイト間相互作用には、FLEX と\ ``hwave_sc``\ のどちらでもボンド分解チャネルが必要で、使わない場合はエラーになります (:ref:`flex_so_bond_tutorial`\ 、\ :ref:`sc_so_bond_static`\ 、\ :ref:`sc_so_bond_dynamic`)。
- ボンド分解チャネルを使う\ ``frequency = "dynamic"``\ は、IR 基底と\ ``gpu_required = true``\ に対応していません。
- ``hwave_sc``\ で使えるのは\ ``eigenvalue_method = "arnoldi"``\ だけです (:ref:`sc_spin_orbital`)。
- ``hwave_tsweep``\ には\ ``warm_start = false``\ が必要です。ボンド分解チャネルを使う場合は\ ``run_eliashberg = false``\ も必要です (:ref:`sc_tsweep`)。

**GPU**

- 自動テストは CPU だけで実行しています。長い GPU 計算の前に、小さい計算を実際の環境で\ ``gpu = false``\ の結果と比べてください。

開発版の計算結果
================

FLEX、\ ``hwave_sc``\ 、\ ``hwave_tsweep``\ は、リリースまでに何度も変更されました。\ ``develop``\ ブランチからインストールした版で行った計算はやり直してください。個々の変更はチュートリアルに記載しています (:ref:`flex_second_order_tutorial`\ 、\ :ref:`sc_eigen_convergence`\ など)。

``hwave_tsweep``\ をスクリプトから呼び出している場合は、終了コードに注意してください。いずれかの温度の計算がエラーで終わると、\ ``--keep-going``\ を付けた場合も終了コード 1 を返すようになりました。FLEX が収束しなかっただけの計算はエラーに含めませんが、Eliashberg 方程式の固有値が収束しなかった場合はエラーになります。\ ``frequency = "dynamic"``\ と\ ``chi0q_mode = "flex"``\ で Eliashberg 方程式も解く場合は、入力の\ ``[file.output]``\ に、\ ``flex_green`` (既定値は\ ``"green.npz"``) と同じ名前の\ ``green``\ が必要です。これは、\ ``flex_green``\ のファイルがすでにある場合を除き、最初の計算の前に検査されます。
