==========================================
チュートリアル: FLEXソルバー
==========================================

本チュートリアルでは、H-waveのFLEX
(Fluctuation Exchange Approximation; ゆらぎ交換近似) ソルバーの使い方を
説明します。FLEXはRPAを拡張し、裸のグリーン関数の代わりに
ドレスド（自己無撞着な）グリーン関数を用いることで、
相関電子系のより正確な記述を提供します。

サンプルファイルは\ ``docs/ja/source/flex/sample``\ ディレクトリにあります。


概要
----------------------------

FLEX近似 [1]_ は遍歴電子系のための自己無撞着ダイアグラム法です。
裸のグリーン関数\ :math:`G_0`\ を用いるRPAと異なり、
FLEXは以下の自己無撞着ループを収束まで繰り返します:

1. Dyson方程式からドレスドグリーン関数\ :math:`G(\mathbf{k}, i\omega_n)`\ を計算
2. ドレスド\ :math:`G`\ から裸感受率\ :math:`\chi_0(\mathbf{q}, i\nu_m)`\ を計算
3. 相互作用をスピンチャネルと電荷チャネルに分解
4. スピン/電荷感受率\ :math:`\chi_s`, :math:`\chi_c`\ のRPA方程式を解く
5. 有効相互作用\ :math:`V_{\mathrm{eff}}`\ を構成
6. FFT畳み込みにより自己エネルギー\ :math:`\Sigma(\mathbf{k}, i\omega_n)`\ を計算
7. 収束判定; 未収束なら1に戻る

.. note::

   電子数を\ ``filling`` / ``Ncond``\ で固定する場合（``mu``\ を固定しない場合）、FLEX
   は各SCF反復で化学ポテンシャル\ :math:`\mu`\ を\ *ドレスされた*\ Green関数から解き直し、
   自己エネルギーが成長しても目標フィリングが自己無撞着に保たれるようにします。この
   ため各反復で\ ``FLEX._find_mu_dressed: mu = ...``\ の行が出力され、収束した
   :math:`\mu`\ （および正確な反復回数）は\ :math:`\mu`\ を非相互作用値に固定した計算とは
   異なります。本チュートリアルに示す反復回数・収束値はすべて例示であり、バージョンや
   環境によって多少変わり得ます。


理論
----------------------------

ドレスドグリーン関数
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

ドレスドグリーン関数はDyson方程式から得られます:

.. math::

   G(\mathbf{k}, i\omega_n)
   = \left[ G_0^{-1}(\mathbf{k}, i\omega_n) - \Sigma(\mathbf{k}, i\omega_n) \right]^{-1}

ここで\ :math:`G_0^{-1}(\mathbf{k}, i\omega_n) = i\omega_n + \mu - H_0(\mathbf{k})`
は裸のグリーン関数の逆です。

スピン・電荷感受率
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

裸感受率はドレスドグリーン関数から計算されます:

.. math::

   \chi_0(\mathbf{q}, i\nu_m) = -\frac{T}{N_k} \sum_{\mathbf{k}, n}
   G(\mathbf{k}+\mathbf{q}, i\omega_n + i\nu_m)\, G(\mathbf{k}, i\omega_n)

スピン感受率と電荷感受率は:

.. math::

   \chi_s = \left[ I - \chi_0 \, U_s \right]^{-1} \chi_0

.. math::

   \chi_c = \left[ I + \chi_0 \, U_c \right]^{-1} \chi_0

ここで\ :math:`U_s`, :math:`U_c`\ は全相互作用ハミルトニアンから
分解されたスピンおよび電荷相互作用頂点です。
単一バンドHubbardモデルでは\ :math:`U_s = U_c = U`\ となります。

有効相互作用
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FLEX有効相互作用はスピンゆらぎと電荷ゆらぎを結合します [1]_:

.. math::

   V_{\mathrm{eff}}(\mathbf{q}, i\nu_m)
   = W \left[ \frac{3}{2}\chi_s
            + \frac{1}{2}\chi_c - \chi_0 \right] W

ここで\ :math:`W`\ は裸の相互作用頂点です。
:math:`\chi_0`\ は **1回だけ** 減算します。最低次では\ :math:`\chi_s = \chi_c = \chi_0`
となるため括弧内は\ :math:`\chi_0`\ に帰着し、:math:`V_{\mathrm{eff}} = W \chi_0 W`
（2次の\ :math:`U^2`\ バブル）を与えます。この1回の減算により、:math:`\chi_s`\ と
:math:`\chi_c`\ に含まれる二重計上された2次ダイアグラムが除去されます。

自己エネルギー
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

自己エネルギーは実空間・虚時間での畳み込みにより計算されます:

.. math::

   \Sigma(\mathbf{r}, \tau) = V_{\mathrm{eff}}(\mathbf{r}, \tau) \cdot G(\mathbf{r}, \tau)

この要素ごとの（Hadamard）積はFFTを用いて効率的に評価されます。

.. _flex_scope:

近似の適用範囲
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FLEXは保存近似（Baym--Kadanoff近似）であり、自己エネルギーに対してRPA的な
粒子--空孔バブルおよびラダー級数を足し上げます。一方で、電子が三角形の
フェルミオンループを介して *2本* のゆらぎ伝播子に結合する
Aslamazov--Larkin (AL) 型および Maki--Thompson (MT) 型の頂点補正
（モード間結合）は **含みません**。これらの高次補正はFLEXの枠組みの外であり、
ここでは評価されません。2つのスピンゆらぎから生成される電荷・軌道ゆらぎが
重要となる場合（例：Onari--Kontaniの軌道ゆらぎ機構 [2]_）には効くことがあります。

また\ ``calc_scheme = "reduced"``\ スキームでは、
スピン/電荷バーテックスを相互作用の密度--密度成分で構成します。
バージョン 2.0 以降、``reduced``\ はデフォルトではありません。デフォルトは
``calc_scheme = "auto"``\ であり、``reduced``\ は H-wave 1.0.x の挙動を
再現するための明示的なオプトアウト（文書化された近似であり、構成時に一度
警告が出力されます）という位置づけです。``auto``\ は\ ``Exchange``/``PairHop``
がある場合、自動的に\ ``general``\ を選択します---これらは密度--密度成分の頂点を
**一切持たない** ため\ ``reduced``\ では近似すらできず、明示的な\ ``reduced``\ で
これらを与えると\ ``ValueError``\ となり、``calc_scheme = "general"``\ への
切り替えが案内されます（以前の開発版では警告付きで受理され、相互作用は無音で
効果ゼロになっていました）。``auto``\ は同様に、``CoulombInter``\ 、
``Hund``\ 、``Ising``\ 、または集約された\ ``Coulomb``\ 相互作用が指定
されている場合にも自動的に\ ``general``\ を選択します。これらは
``reduced``\ では厳密に表現できない cross 族の頂点内容を持つためです。
``PairLift``\ はどのスキーム
でも受理されます：その粒子-正孔頂点は厳密にゼロであり、感受率チャネルから
落とすことは近似ではなく厳密です。
したがってこのスキームでの「FLEX」は *厳密ではなく*、密度--密度かつ
AL/MTを含まないゆらぎ交換近似のレベルである点に注意してください。

一方、\ ``calc_scheme = "general"``\ スキームでは、off-diagonalな完全な
Kanamori頂点を **保持** します。これはMochizuki--Yanase--Ogata (MYO) [3]_
（およびTakimoto--Hotta--Ueda (THU) [4]_ により裏付けられた）に従う
常磁性の完全頂点（full-vertex）の定式化です。MYO規約のもとで
行列形式のスピン相互作用行列\ :math:`\hat{U}^s`\ と
電荷相互作用行列\ :math:`\hat{U}^c`\ を構成し、行列形式のRPA方程式を解いて
:math:`\chi_s`/:math:`\chi_c`\ を求め、ゆらぎ相互作用を
:math:`V = \tfrac{3}{2}\hat{U}^s[\chi_s - \chi_0]\hat{U}^s
+ \tfrac{1}{2}\hat{U}^c[\chi_c - \chi_0]\hat{U}^c + W^{(2)}`\ 、
すなわち3次以上の ring 級数と\ ``flex_second_order``\ で選択される
2次カーネル\ :math:`W^{(2)}`\ （後述）の和として組み立てます。したがって\ ``"general"``\ ではoff-diagonalの頂点は
**無視されず**、密度--密度縮約の警告も抑制されます。なお上記のAL/MT型の
頂点補正は、``"general"``\ スキームにおいてもFLEXの枠組みの外にあります。

.. [1] N. E. Bickers and D. J. Scalapino,
   Ann. Phys. (N.Y.) **193**, 206 (1989).

.. [2] H. Kontani and S. Onari,
   Phys. Rev. Lett. **104**, 157001 (2010).

.. [3] M. Mochizuki, Y. Yanase, and M. Ogata,
   J. Phys. Soc. Jpn. (cond-mat/0407094).

.. [4] T. Takimoto, T. Hotta, and K. Ueda,
   Phys. Rev. B **69**, 104504 (2004); cond-mat/0309575.


.. _flex_second_order_tutorial:

有効相互作用の2次（``flex_second_order``\ ）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``calc_scheme = "general"``\ では、有効相互作用の2次の部分
:math:`W^{(2)}`\ は厳密な **局所** 2次カーネル
（``[mode.param] flex_second_order = "local"``\ 。デフォルトであり、受け付けられる
唯一の値です）から構築されます。これは
全てのオンサイト相互作用項の2次、オフサイト密度項の直接スケルトン、および
全てのオンサイト・オフサイト混合図を含みます。残るのは2つのオフサイト頂点の
交換スケルトンだけで、これは\ ``longitudinal_bond_channels = true``\ に
委ねられます（式と分類は\ :ref:`flex_second_order_kernel`\ を参照）。

2.0.0 のリリース前の開発版は Takimoto-Hotta-Ueda の式
:math:`-\tfrac{1}{4}(\hat{U}^s+\hat{U}^c)\chi_0(\hat{U}^s+\hat{U}^c)`\ を
使っていました。これは単一バンドの Hubbard 相互作用についてのみ2次で厳密です。
この式は\ ``flex_second_order = "takimoto"``\ として選択できましたが、廃止されました
（issue #253）。現在この値は起動時に\ ``"local"``\ を案内するメッセージとともに
拒否されます。したがって 2.0.0 のリリース前の開発版の結果を設定で再現することはもはや
できません。再現が必要な場合は、当時のリビジョンを使ってください。

**何が変わるか。** ``CoulombIntra``\ のみの単一バンド入力では、2.0.0 の
リリース前の開発版と結果が丸め誤差の範囲で一致します。ボンド分解チャネル（``longitudinal_bond_channels = true``\ ）を
有効にした単一バンドの\ :math:`U + V`\ 入力も同様に一致します（ボンド分解
チャネルはもともと直接\ :math:`V`\ の2次を厳密に含んでいました）。一方、
多軌道のオンサイト相互作用（:math:`U'`\ ・\ ``Hund``\ ・\ ``Ising``\ ・
``Exchange``\ ・\ ``PairHop``\ ・\ ``PairLift``\ ）と、ボンド分解チャネルを
使わないオフサイト相互作用では、\ ``calc_scheme = "general"``\ の結果が
変わります。

**オンサイト同一軌道行（縮退行）は拒否されます。** ``"local"``\ では、
``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・
``PairHop``\ ・\ ``PairLift``\ のオンサイト同一軌道の行、すなわち
``rx = ry = rz = 0``\ かつ軌道添字が等しい行があると起動時に停止します。
このような行は二体項ではありません。一体のレベルシフト、実質的な
``CoulombIntra``\ 、あるいは恒等的にゼロのいずれかに帰着するためです。
メッセージにはその種類に対する等価な宣言
（多くは\ ``CoulombIntra``\ の項と transfer ファイルへのレベルシフト）が
示されます。メッセージに従って相互作用ファイルを書き直してください。

**収束について。** 2.0.0 のリリース前の開発版と比べて SCF の経路は変わり得ます。2軌道の
自己無撞着テスト系（オンサイト\ :math:`U`\ ・\ :math:`U'`\ ・
``Hund``\ とオフサイト\ :math:`V`\ 、Anderson 混合）では両方のカーネルで反復
回数は同じ（``flex_hartree_fock = true``\ なしで 9 回、ありで 11 回）でした。以前収束していた
計算が収束しなくなった場合は、\ ``IterationMax``\ を増やし、\ ``Mix``\ を
小さくし、Anderson 混合（``mixing_scheme = "anderson"``\ 。ソルバーの
デフォルトは\ ``"linear"``\ です）に切り替える（すでに使っている場合はそのまま
維持する）とともに、廃止されたカーネルで作られたシードからではなく
:math:`\Sigma = 0`\ から開始してください。\ :math:`\Sigma = 0`\ から開始するには
``[file.input]``\ セクションから\ ``sigma_init``\ の指定を外します。
そのようなシードも受け付けられます。\ ``flex_second_order = "takimoto"``\ で
記録されたシードは、通常のシードの検査を通れば初期値としてのみ使われ、各反復は
``"local"``\ で計算されます（収束した結果は\ ``"local"``\ の不動点です）。ソルバーは
その旨の警告を出します。この記録の導入前（2.0.0 の
リリース前の開発版）に出力されたアーカイブにはカーネルの記録が無いため、出るのは情報メッセージだけです。


.. _flex_near_instability:

不安定性近傍での計算
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

強結合の計算は磁気的・電荷的な不安定性に近づくことがあります。Stoner
因子がおよそ 0.99 を超える、あるいはログの\ ``guards:``\ 行が報告する
ボンドの条件数の最小値（``cond_min``\ ）が
``[mode.param] longitudinal_bond_cond_tol``\ の1桁以内に入る、といった
状況です。この領域では自己無撞着計算が硬く（stiff）なり、不動点が複数
存在し得ます。以下の運用指針に従ってください。なお、この節で挙げる
キーはすべて\ ``[mode.param]``\ テーブルのものです。

.. code-block:: toml

   [mode.param]
     mixing_scheme = "linear"
     Mix = 0.02
     flex_hartree_fock = true
     flex_guard_policy = "warn"


- **線形混合を小さな刻みで使う。** ``mixing_scheme = "linear"``\ と
  ``Mix <= 0.03``\ を用います。刻みが大きいと不安定領域へ行き過ぎ、
  ドレスされたバーテックスが発散的に大きくなってガードが実行を
  停止します。
- **温度を小刻みに下げてウォームスタートする。** 温度を降順にたどり、
  各計算は1つ前のわずかに高い温度で収束した自己エネルギーから開始
  します（``[file.input] sigma_init``\ ）。掃引の最低温度からいきなり
  計算すると、降順のはしごなら収束する点でも失敗することがあります。
- **解が因果的であることを確認する。** ループは、\ :math:`\omega_n > 0`\ で
  :math:`[\Sigma(i\omega_n) - \Sigma(i\omega_n)^\dagger]/2i`\ が正の固有値を持つ
  自己エネルギーに収束することがあります。これは物理的な解ではありません。
  そのとき計算は WARNING ``FLEX: the final self-energy is not causal``\ を出力し、
  ``scf_status.dat``\ の\ ``sigma_max_im_eigenvalue``\ は丸め誤差を超えて正になります（対処法も含めて
  :ref:`flex_causality`\ を参照）。
- **Anderson 混合の結果は線形混合で計算し直して確認する。** 1軌道
  Hubbard モデルの :math:`U = 8t`\ では、Anderson 混合が非物理的な
  不動点（対形成固有値が増大せず飽和する解）に落ち着く例が観測されて
  います。報告する前に同じ点を線形混合で再計算してください。
- ``[mode.param]``\ で ``flex_guard_policy = "warn"`` **を設定するのは
  一時的な逸脱を通すときだけにする。** 等時刻密度の対称性
  （``flex_hf_density_tol``\ ）やボンドの条件数
  （``longitudinal_bond_cond_tol``\ ）が許容値に違反した反復を、実行を
  停止せずに継続させる設定です。厳密に特異な連立方程式や非有限な値が
  生じた場合は、いずれの設定でも実行は停止します。この設定が許容するのは
  特異に近い分母であって、特異な分母ではありません。最終状態の検査はこの
  設定によらず行われるため、最終状態の等時刻密度の偏差が
  ``flex_hf_density_tol``\ を超える場合も、最後の写像がボンドのガードの
  違反をこの設定で通り抜けていた場合も、実行は拒否されます（後者の拒否は
  最後の写像の条件数の最小値を報告します）。通過させた違反の件数は出力の
  ``flex_guard_violations``\ に記録されます。これは反復の回数ではなく
  違反 **事象** の件数で、密度については1反復につき1件、ボンドのガードに
  ついては該当する（チャネル, 振動数, :math:`q`\ 点）ごとに1件を数える
  ため、1回の反復が複数件を寄与することがあります。

反復ごとに出力される\ ``guards:``\ 行を読み、違反が減衰していること
（密度の偏差が\ ``flex_hf_density_tol``\ を下回り、\ ``cond_min``\ が
``longitudinal_bond_cond_tol``\ を上回るところまで戻り、そのまま留まる
こと）を確認してください。

.. code-block:: text

      guards: density hermitian 3.2e-10 (tol 1.0e-08)  bond cond_min spin 4.1e-03 charge 2.7e-01 (tol 1.0e-03)

この行は、等時刻密度のエルミート対称性の相対 Frobenius 偏差を
``flex_hf_density_tol``\ と並べて示し、\ ``longitudinal_bond_channels =
true``\ の場合はさらに、その反復の写像におけるスピン・電荷 RPA 分母の
条件数の最小値を\ ``longitudinal_bond_cond_tol``\ と並べて示します。
GPU 経路では、条件の良い写像で値の代わりに\ ``in bracket [low, up]``\ が
出力されることがあります。デバイス上のバウンドだけでどのブロックも
不合格になり得ないことが示されたため厳密な分解を省略したもので、厳密な
最小値はこの範囲にあります（\ ``longitudinal_bond_guard_exact``\ 。
最後の写像は常に厳密です）。

掃引では自動実行の側はデフォルトの\ ``flex_guard_policy = "refuse"``
のままにし、\ ``"warn"``\ は原因を確認した個別の点にのみ使ってください。
後処理スクリプトでは、収束した結果を採用する前に
``flex_guard_violations``\ が\ ``0``\ であることを確認してください。
件数は事象単位で数えるため、ボンドのガードでは硬い反復が1回あるだけで
多数の件数になり得ます。実際に影響を受けた反復の数は\ ``guards:``\ 行で
確認してください。

許容値そのもの（``flex_hf_density_tol``\ ・
``longitudinal_bond_cond_tol``\ ）は、意図的に硬い領域を調べるための
つまみであり、ガードを黙らせるためのものではありません。下限を
引き下げれば、増幅された丸め誤差に支配された数値のまま計算が
続いてしまいます。したがって、最終状態で拒否されたときの対処は
``flex_hf_density_tol``\ を引き上げることでも
``longitudinal_bond_cond_tol``\ を引き下げることでもありません。
``Mix``\ をより小さくし、温度の刻みをより細かくしてください。

サンプル 1: 1軌道Hubbardモデル
-----------------------------------------

モデル
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

最初のサンプルは、二次元正方格子上のハーフフィリング (:math:`n = 1`)
における **1軌道Hubbardモデル** です。

.. math::

   H = \sum_{i,j,\sigma} T_{ij}\,
       c^\dagger_{i\sigma} c_{j\sigma}
     + U \sum_i n_{i\uparrow} n_{i\downarrow}

最近接の行列要素\ :math:`T_1 = 1.0`\ 、
一方の対角方向のみ（変位\ :math:`(1,1)`\ と\ :math:`(-1,-1)`\ ）の
次近接の行列要素\ :math:`T_2 = 0.5`\ 、
オンサイトクーロン斥力\ :math:`U = 4.0`\ 、
温度\ :math:`T = 0.5`\ を使用します。

このモデルは\ :math:`\mathbf{Q} = (\pi, \pi)`\ にピークを持つ
強い反強磁性 (AF) スピンゆらぎを示すことが知られています。

入力ファイルの準備
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

サンプルファイルは\ ``docs/ja/source/flex/sample/1orb/``\ にあります。

**パラメータファイル** (``input.toml``):

.. literalinclude:: ../sample/1orb/input.toml

主要パラメータ:

- ``mode = "FLEX"``: FLEXソルバーを選択
- ``T = 0.5``: 温度
- ``CellShape = [8, 8, 1]``: 2D系の 8 x 8 k点メッシュ
- ``Nmat = 64``: 松原周波数の数
- ``filling = 0.5``: 1サイトあたりの目標電子数（ハーフフィリング）。``filling``
  （または\ ``Ncond``\ ）を指定すると、FLEX は各SCF反復でドレスドGreen関数から化学
  ポテンシャル\ :math:`\mu`\ を解き直し、自己エネルギーが成長してもフィリングを保存
  します。代わりに\ ``mu``\ を指定した場合は固定されます。
- ``coeff_tail = 1.0``\ （省略可）: 松原和の高振動数テール加速係数。``coeff_tail = 1``
  は\ :math:`G`\ の厳密な\ :math:`1/(i\omega_n)`\ 係数（ユニタリ性）に一致するため、
  結果を歪めずに\ ``Nmat``\ に対する収束を加速します。RPAソルバーでもサポートされて
  います。``matsubara_basis = "ir"``\ の場合は不要のため無視されます。
- ``IterationMax = 100``: SCF反復の最大回数
- ``Mix = 0.2``: 自己エネルギー更新の混合パラメータ
  (:math:`\Sigma_{\mathrm{new}} = (1 - \alpha)\Sigma_{\mathrm{old}} + \alpha\Sigma_{\mathrm{calc}}`)
- ``EPS = 6``: 収束判定基準\ :math:`10^{-6}`

**格子情報** (``geom.dat``):

.. literalinclude:: ../sample/1orb/geom.dat

原点に1つの軌道。

**トランスファー積分** (``transfer.dat``):

.. literalinclude:: ../sample/1orb/transfer.dat

正方格子上の最近接 (:math:`T_1 = 1.0`) および次近接 (:math:`T_2 = 0.5`) の行列要素。
このファイルには\ :math:`c^\dagger_{i\sigma} c_{j\sigma}`\ の係数を、
負号を付けずにそのまま書きます。対角方向は\ :math:`(1,1)`\ のみで、
:math:`(1,-1)`\ 方向は含まれません。FLEX は Transfer と Extern のファイルに RPA と同じ検査を行います（有限でない係数は拒否され、Extern についてはさらに軌道インデックス・ヘッダ・エルミート性も検査されます）。\ :doc:`/rpa/filespecification/inputfiles/interaction`\ を参照してください。

**オンサイト相互作用** (``coulombintra.dat``):

.. literalinclude:: ../sample/1orb/coulombintra.dat

オンサイトクーロン斥力\ :math:`U = 4.0`\ 。


計算の実行
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

    $ cd docs/ja/source/flex/sample/1orb
    $ hwave input.toml

出力ログにSCFの収束過程が表示されます:

.. code-block:: text

    FLEX iteration 1/100
    FLEX._find_mu_dressed: mu = -0.398893
      convergence: |dSigma|/|Sigma| = 1.000e+00
      Stoner factor max_q eig[U chi0(q, i nu = 0)]: spin 1.055812 at q = (0.5, 0.5, 0); charge -0.682922 at q = (0, 0, 0)
    FLEX iteration 2/100
    FLEX._find_mu_dressed: mu = -0.291966
      convergence: |dSigma|/|Sigma| = 9.876e-01
    ...
    FLEX iteration 64/100
    FLEX._find_mu_dressed: mu = -0.249146
      convergence: |dSigma|/|Sigma| = 9.241e-07
      Stoner factor max_q eig[U chi0(q, i nu = 0)]: spin 0.689976 at q = (0.5, 0.5, 0); charge -0.503243 at q = (0, 0, 0)
    FLEX converged after 64 iterations


計算結果
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

ソルバーは\ ``output``\ ディレクトリに以下の出力ファイルを生成します
（\ ``scf_status.dat``\ は収束しなかった場合にも出力されます）:

- ``chi0q.npz``: 裸感受率\ :math:`\chi_0(\mathbf{q}, i\nu_m)`
- ``chiq_s.npz``: スピン感受率\ :math:`\chi_s(\mathbf{q}, i\nu_m)`
- ``chiq_c.npz``: 電荷感受率\ :math:`\chi_c(\mathbf{q}, i\nu_m)`
- ``chiq.npz``: 結合感受率ファイル
- ``sigma.npz``: 自己エネルギー\ :math:`\Sigma(\mathbf{k}, i\omega_n)`\ （``flex_hartree_fock = true``
  では2つの成分\ ``sigma_static``\ ・\ ``sigma_fluct``\ 、マーカー\ ``sigma_convention = "split"``\ 、
  収束の来歴も含みます。:ref:`flex_bond_hf_tutorial`\ 、IR 基底上のこのような計算のファイルは
  :ref:`IR 基底上の Hartree-Fock <flex_hf_ir_tutorial>`\ を参照。二重計数補正を使うと
  :ref:`flex_hf_double_counting_tutorial`\ の4つのメンバーも加わります）。
  ``calc_scheme = "general"``\ では\ ``flex_second_order``\ と
  ``flex_second_order_schema``\ も記録されます
- ``green.npz``: ドレスドグリーン関数\ :math:`G(\mathbf{k}, i\omega_n)`
  （``calc_scheme = "general"``\ では\ ``sigma.npz``\ と同様に
  ``flex_second_order``\ および\ ``flex_second_order_schema``\ の2つの
  フィールドを含みます）
- ``energy.dat``: 粒子数\ ``NCond``\ 、スピン\ ``Sz``\ 、収束した化学ポテンシャル
  ``ChemicalPotential`` :math:`\mu`\ を記載したテキストファイル。
- ``scf_status.dat``: SCFループの収束状態（収束したか、最後の残差、\ ``eps``\ 、
  ステップ数）と、最終的な自己エネルギーが因果的かどうか（\ :ref:`flex_causality`\ ）。
  収束しなかった場合にも出力されます。
  :ref:`subsec:scf_status_flex.dat`\ を参照。

.. note::

   ``energy.dat``\ 出力（``[file.output]``\ の\ ``energy``\ キーで有効化）は最終的な
   ドレスドグリーン関数から書き出されます。:math:`\mu`\ 固定モード（``filling`` /
   ``Ncond``\ の代わりに\ ``mu``\ を指定）では\ ``NCond``\ 行がその\ :math:`\mu`\ における
   粒子数を与えるので、複数の固定\ :math:`\mu`\ で計算を実行すれば
   :math:`\mu`-:math:`N`\ 関係が得られます。``Sz``\ は常磁性（spin-free）計算では 0
   となり、スピン依存（spin-diagonal / spinful）計算でのみ非ゼロになります。

.. _flex_sigma_init:

SCFループのウォームスタート（``sigma_init``\ ）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FLEX はデフォルトで自己無撞着ループを\ :math:`\Sigma = 0`\ から始めます。
``[file.input]``\ の\ ``sigma_init``\ に、以前の FLEX 計算が出力した\ ``sigma.npz``
を指定すると、その自己エネルギーからループを開始します:

.. warning::

   軌道ペア転置の修正以前に\ ``calc_scheme = "general"``\ で作成された多軌道の
   ``sigma.npz``\ は軌道非対角成分が誤っています。修正後のソルバーは種によらず
   正しい不動点に収束するため結果が汚染されることはありませんが、ウォーム
   スタートとしては不適で、収束を遅らせたり別の解の分枝へ誘導したりする
   （＝種を与える意義を損なう）可能性があります。再生成を推奨します。なお
   その計算の他の出力はいずれにせよ再生成が必要です
   （\ :ref:`移行に関する警告 <flex_general_transpose_fix_ja>`\ を参照）。

.. code-block:: toml

   [file.input]
     sigma_init = "sigma.npz"

これは磁気不安定点の近傍（低温・強いスピン揺らぎ）で特に有効です。そこでは
:math:`\Sigma = 0`\ からの過渡により SCF が\ *振動*\ し（残差\ ``|dSigma|/|Sigma|``
が減少せず 1 付近で停滞）、``IterationMax``\ に達しても収束しません。収束済みの
近傍解 ― 例えば温度を段階的に下げ、各計算に直前（高\ :math:`T`\ ）の\ ``sigma.npz``
を与える ― から始めれば、固定点の近くから反復が始まり振動を回避できます。種は
現在の計算と同じ\ ``CellShape``\ と\ ``Nmat``\ でなければなりません（どちらも即エラー
になります。``sigma.npz``\ は\ ``CellShape``\ を記録するため、体積が同じでも
``[2,8,1]``\ と\ ``[4,4,1]``\ のようなアスペクト比違いも検出されます）。
continuation スイープでは\ ``Nmat``\ と\ ``CellShape``\ を固定してください。
U や T のスキャンの刻みの選び方と、遠すぎるシードの見分け方は
:ref:`flex_stoner_divergence`\ を参照してください。

アーカイブを種として使う前に確認するには、\ ``hwave_sigma_split --check sigma.npz``\ を
実行します。\ :math:`\Sigma(\mathbf{k}, i\omega_n) = \Sigma(\mathbf{k}, -i\omega_n)^\dagger`\ からの
相対偏差を表示し、\ ``--asymmetry-tol``\ を超えると終了ステータス 1 を返します
（\ :ref:`flex_bond_hf_tutorial`\ を参照）。

``calc_scheme = "general"``\ のシードは、どの2次カーネルで作られたかも記録
しています。廃止された\ ``"takimoto"``\ カーネルのシードも初期値として警告付きで
受け付けられます（記録が無い場合、すなわち reduced スキームのアーカイブや、本キーの導入前
（2.0.0 のリリース前の開発版）に出力されたアーカイブの場合は INFO レベルの情報
メッセージを出します）。そのような計算が収束しない場合は
:math:`\Sigma = 0`\ から再開してください。\ :ref:`flex_second_order_tutorial`\ を参照。

.. note::

   ``sigma_init``\ のパスは\ ``[file.input] path_to_input``\ からの相対で解決され
   ます。一方、前の計算の\ ``sigma.npz``\ は\ ``[file.output] path_to_output``\ に
   書き出されています。スイープでは、前の\ ``sigma.npz``\ を入力ディレクトリに
   コピーするか、相対パスで前の出力ディレクトリを直接指してください。例::

      [file.input]
        path_to_input = "."
        sigma_init = "run_T0.50/output/sigma.npz"

.. _flex_stoner_divergence:

Stoner 因子と発散した計算
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

ログには、各反復がバブルの静的不安定にどれだけ近いかが出力されます。この行は
最初と最後の反復（および後述の発散の兆候があるとき）に INFO レベルで、それ以外の
反復では DEBUG レベルで出力されます。

.. code-block:: text

      Stoner factor max_q eig[U chi0(q, i nu = 0)]: spin 0.689976 at q = (0.5, 0.5, 0); charge -0.503243 at q = (0, 0, 0)

各チャネルの値は

.. math::

   \lambda = \max_{\mathbf{q}} \max \left\{ e \in \mathbb{R} :
   e \in \mathrm{eig}\left[-\chi_0(\mathbf{q}, i\nu = 0)\, W(\mathbf{q})\right]
   \right\}

で、\ **実**\ 固有値の最大値です（\ :math:`1 + \chi_0 W`\ を特異にするのは 1 に達する
実固有値だけです。\ :math:`|\mathrm{Im}\,e| \le 10^{-6} \max|e|`\ のとき実とみなします）。
スピン軌道相互作用を含む非エルミートな積などで複素共役対がより右にある場合は、
行に\ ``(max Re over complex pairs ...)``\ が付きます。\ :math:`\chi_0`\ はその反復の dressed Green 関数から作ったバブル、
:math:`W`\ はそのチャネルの和\ :math:`[1 + \chi_0 W]^{-1}\chi_0`\ のバーテックスで、
``calc_scheme = "reduced"``\ ではスピン\ :math:`W = -U_s`\ 、電荷\ :math:`+U_c`\ 、
``"general"``\ では軌道の完全なバーテックス、スピン軌道 FLEX では反対称化した
バーテックスによる 1 つの\ ``spinful``\ の値です。1 バンド Hubbard 模型ではスピンの値は
:math:`U \max_{\mathbf{q}} \chi_0(\mathbf{q}, 0)`\ です。\ :math:`\mathbf{q}`\ は
逆格子ベクトル単位です。ボンド分解経路（\ ``longitudinal_bond_channels = true``\ ）では
ボンド分解したバブルとバーテックスでの同じ値が、最終反復にだけ
``RPA pole indicator (final map) max_q eig[chibar S] (spin) / eig[-chibar C] (charge) (q, i nu = 0)``
というラベルで出力され（\ :ref:`bond_rpa_pole`\ ）、
それ以外の反復では条件数ガードの行がその役割を担います。

読み方: :math:`\lambda \ge 1`\ は、そのバブルに対してチャネルの和が静的に不安定で
あることを意味します。物理的な FLEX 解は 1 未満にとどまり、1 からの距離が不安定点への
近さを表します。コールドスタートでは 1 を超えた値から始まって回復することがあります
（上のサンプルは 1.056 から始まります）。数値的に収束した解が 1 以上で終わることもあり
（たとえば化学ポテンシャルを固定した場合）、そのとき計算は警告を出して出力に印を付けます
（下の\ :ref:`静的 RPA 極を越えた最終反復 <flex_onsite_rpa_pole>`\ ）。warm start による U スキャンの刻みの
目安（大まかな経験則）: 最初の写像は新しい U と前の自己エネルギーを使うので、前の計算が
:math:`\lambda`\ で終わっていれば最初の値はおよそ\ :math:`\lambda (U + \Delta U)/U`\ で、
これを 1 未満に保つには\ :math:`\Delta U / U < (1 - \lambda)/\lambda`\ です
（\ :math:`\lambda = 0.95`\ で約 5 %）。これは、チャネルの全ての相互作用パラメータが U と
ともにスケールすること（V、U'、J を固定する場合は成り立ちません）、\ :math:`\chi_0`\ が
前の自己エネルギーでの値のままであること、最初の写像で 1 未満なら十分であること、を仮定
しています。いずれも保証されず、最初の値が 1 未満でも収束は保証されません。はっきり
小さい刻みを取り、ログの最初の反復の値を確認してください。温度スキャンでも同様に
最初の反復の値を確認してください。

あるチャネルで\ :math:`\lambda \ge 1`\ が 3 反復続けて\ :math:`|d\Sigma|/|\Sigma| \ge 0.5`\ と
同時に起こるか、刻みが有限でない場合、ログに一度だけ警告
（\ ``FLEX iteration N looks divergent: ...``\ ）が出ます。この警告で計算は止まりません。

.. _flex_onsite_rpa_pole:

**静的 RPA 極を越えた最終反復。** 結果がそのチャネルの極を越えているか
（\ :math:`\lambda \ge 1`\ ）は、最終反復の値で決まります。保存される\ ``chiq``\ は
その反復のバブルから dress したものだからです。収束した計算（\ ``scf_status.dat``\ で
``converged = true``\ ）がそこで終わることもあり、そのとき dress した感受率は安定な状態を
表しません。サイト上の経路（\ ``longitudinal_bond_channels``\ なし。\ ``flex_hartree_fock``\ の
有無を問わず、スピン軌道の計算を含む）はそのとき次のようにします。

- SCF ループの終了時に WARNING を 1 回出力し、チャネル、値、q を示します。

  .. code-block:: text

     FLEX (final iterate): the static RPA denominator is past its pole in the spin channel: max_q eig[chibar S](q, i nu = 0) = 1.228113 >= 1 at q = (0, 0, 0). Nothing refuses this state, so the run continues, ...

- :ref:`bond_rpa_pole`\ のキー\ ``rpa_past_pole``\ 、\ ``rpa_pole_indicator_<channel>``\ 、
  ``rpa_pole_q_<channel>``\ （チャネルは\ ``spin``\ と\ ``charge``\ 、または\ ``spinful``\ ）を、
  dress した感受率のアーカイブ\ ``chiq_s``\ 、\ ``chiq_c``\ 、結合した\ ``chiq``\ にだけ書きます
  （スピン軌道の計算は\ ``[file.output] chiq``\ を設定したときだけ感受率を、したがってキーを
  書きます）。\ ``chi0q``\ 、\ ``green``\ 、\ ``sigma``\ 、\ ``scf_status.dat``\ には書きません。
- ``hwave.qlms.run``\ が返す辞書に\ ``"rpa_past_pole": True``\ を加えます（極を越えた
  ボンド計算でも同じです）。

極より下では、判定が行われすべてのチャネルの指標が有限のとき、その辞書は
``"rpa_past_pole": False``\ を持ちます（サイト上の計算でもボンドの計算でも同じです）。
判定が行われなかったか不完全なとき、すなわち\ ``IterationMax = 0``\ 、
:math:`i\nu = 0`\ の点を持たない IR のボソン軸、指標が計算できなかった場合、
指標のない最終のボンド写像のときは、このキーはありません。したがってキーがないことは
「極より下」を意味しません。極より下でもキーは（\ ``False``\ として）あるので、
キーの有無ではなく\ ``res.get("rpa_past_pole") is True``\ で判定してください。

最終反復に静的な指標が無いときは、そのことを述べます。固有値が求まらなければ
``... could not be computed ...``\ の WARNING を、\ :math:`i\nu = 0`\ の点を持たない IR の
ボソン軸では極を調べないという WARNING を出力します。

数えるのは最終反復だけです。上のコールドスタートのように途中で 1 を超えて回復した場合は
報告しません。拒否はせず、数値も変わりません。\ ``scf_status.dat``\ の形式は変わらず、
``converged``\ は数値的な自己無撞着の意味を保ちます。極より下の計算は以前とまったく同じ
出力ファイルを書きます（上のとおり、\ ``hwave.qlms.run``\ が返す辞書に
``"rpa_past_pole": False``\ が加わるだけです）。値は\ :ref:`bond_rpa_pole`\ の規則（同じ実固有値の規則、対称性で等価な
最大値では平坦化した q の添字が最小のもの）に従うので、複数の q が同値のときは q が Stoner の
行と異なることがあります。この出力を読む\ ``hwave_sc``\ の計算（\ ``chi0q_mode = "flex"``\ ）は
同じキーを書きます（\ :ref:`bond_rpa_pole`\ ）。通常の RPA ソルバ（\ ``mode = "RPA"``\ ）には
このチェックはありません。

自己エネルギーが発散すると、\ :math:`N(\mu)`\ が粒子数として振る舞わなくなるため、
通常は化学ポテンシャル探索で計算が停止します。正常な\ :math:`N(\mu)`\ は 0 から状態数まで
変化するので、その間の目標値には必ず到達します。目標値がその範囲内なのに探索が失敗した
場合、エラーは自己エネルギーの発散を指摘し、バンド窓（裸のバンド範囲を\ :math:`1 + 10T`\ だけ
広げた範囲）での\ :math:`N(\mu)`\ の異常（平坦、非有限、物理的範囲外、非単調）も
示します。フィリングを原因とはせず、これらの原因をそのまま示します。次は
1 バンド模型で、収束した\ :math:`U = 2`\ の自己エネルギーから\ :math:`U = 200`\ へ
warm start した例です。

.. code-block:: text

    RuntimeError: FLEX._find_mu_dressed: chemical-potential root not bracketed
    after expansion to [-7.12485009544407e+31, 7.12485009544407e+31]
    (N-Ncond = -8.0, -8.0). The self-energy has diverged, or ir_wmax does
    not cover the spectrum (N(mu) leaves the physical range [0, 16] over the
    band window [-9, 11] (from -3.12821 to -2.96742)); the target filling is
    reachable, so this is not a problem of the filling or the temperature.
    Check ir_wmax first if the run had converged so far. The last completed
    iteration was 1 with
    |dSigma|/|Sigma| = 1.000e+00 and Stoner factor spin 44.214974 at
    q = (0.5, 0.5, 0); charge -24.889970 at q = (0, 0, 0). Likely causes:
    too large a step in a warm-started scan (U or T; the previous
    self-energy is far from the new fixed point), too large a mixing (Mix),
    or the starting point. Use a smaller U/T step, a smaller Mix, or a cold
    start (no sigma_init).

目標値がその範囲外の場合（例えば\ ``Ncond``\ が状態数より大きい場合）に限り、
メッセージは\ ``Check the target filling/Ncond and temperature``\ となります。
判定には拡張した区間の両端の値を使いません。\ ``matsubara_basis = "ir"``\ では
自己エネルギーによらず遠方の両端で\ :math:`N(\mu)`\ が 0 に近づくため、そこでの値が
等しいこと（上の\ ``N-Ncond = -8.0, -8.0``\ ）だけでは発散の兆候になりません。

``matsubara_basis = "ir"``\ では、同じ失敗は\ ``ir_wmax``\ が dressed スペクトルを
覆っていないことも意味し得ます（IR の\ :math:`N(\mu)`\ は基底のフィットで、基底の
帯域内でのみ有効です）。そのためこの経路ではメッセージが両方の原因を挙げます。
また、拡張した区間で根が見つからなくてもバンド窓上の\ :math:`N(\mu)`\ が目標値を
横切る場合（IR 経路では倍々の拡張が\ ``ir_wmax``\ を飛び越え得ます）、失敗せずに
警告付きでその部分区間で根を求めます。ただし窓上の\ :math:`N(\mu)`\ が健全な
（有限で、物理的範囲内にあり、増加する）場合に限ります。歪んだ窓では上記のエラーに
なります。有限でない自己エネルギーと、0 未満または
状態数を超える目標値は、探索の前に拒否されます。

.. _bond_rpa_pole:

静的 RPA 極（ボンド経路とサイト上の経路）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

ボンド分解経路はボンドバブル\ :math:`\bar\chi`\ を分母\ :math:`1 + s\,\bar\chi W`\ で
dress します（スピンは\ :math:`s = -1`, :math:`W = S`\ 、電荷は\ :math:`s = +1`, :math:`W = C`\ 、
スピン軌道経路の spinful チャネルは\ :math:`s = +1`, :math:`W = \Gamma`\ ）。条件数ガード
（\ ``cond_tol``\ 、\ ``longitudinal_bond_cond_tol``\ ）がこの分母を拒否するのは、極から
およそ\ ``cond_tol``\ 以内に限られます。極を越えると分母は再び良条件になるため、
dress した感受率がもはや正定値でなく、ペアリング固有値が物理的な状態を表さないにもかかわらず、
計算は何も言わずに終了していました。V による電荷不安定性では、ペアリング固有値は極の前後で
滑らかに変化するため、固有値から極の通過を知ることはできません。

すべてのボンド経路は、ボソン振動数 0 で次の指標を計算するようになりました。

.. math::

   \lambda_{\mathrm{RPA}} = \max_{\mathbf{q}} \max \left\{ e \in \mathbb{R} :
   e \in \mathrm{eig}\left[-s\,\bar\chi(\mathbf{q}, i\nu = 0)\, W(\mathbf{q})\right]
   \right\}

すなわちスピンは\ :math:`\mathrm{eig}(\bar\chi S)`\ 、電荷は\ :math:`\mathrm{eig}(-\bar\chi C)`\ 、
spinful チャネルは\ :math:`\mathrm{eig}(-\bar\chi \Gamma)`\ （\ ``sz_packed``\ レイアウトでは
:math:`S_z`\ セクターにわたる最大）です。これは\ :ref:`flex_stoner_divergence`\ の Stoner 因子を
ボンド分解したバブルとバーテックスで評価したもので（「実固有値」の規則も同じ）、サイト外相互作用が
0 のときはサイト上 FLEX の Stoner 因子に一致します。極は\ :math:`\lambda_{\mathrm{RPA}} = 1`\ にあり、
:math:`\lambda_{\mathrm{RPA}} \ge 1`\ のとき極を越えています。\ :math:`\mathbf{q}`\ は、計算を解く
格子（\ ``CellShape / SubShape``\ の格子。\ ``SubShape``\ が 1 でなければ超格子）の逆格子ベクトル
単位で、対称性で等価な最大値が複数あるときは平坦化した q の添字が最小のものを報告します。

- **INFO.** 指標は常に INFO レベルで出力されます。\ ``hwave_sc``\ は
  ``RPA pole indicator max_q eig[-sign chibar W](q, i nu = 0): spin ... at q = (...); charge ...``
  を書き、FLEX は最終反復の
  ``RPA pole indicator (final map) max_q eig[chibar S] (spin) / eig[-chibar C] (charge) (q, i nu = 0): spin ...; charge ...``
  行に書きます。
- **WARNING.** 極を越えると WARNING を 1 回だけ出力します（FLEX では SCF ループの終了時に、
  最終マップについてのみ。自己無撞着計算の途中の一時的な逸脱は報告しません）。WARNING は
  チャネル、指標、q と、そこで dress した感受率が正定値でないこと、それがペアリング固有値に
  とって何を意味するかを述べます。そのような\ :math:`\lambda`\ を\ :math:`T_c`\ や相境界の解析に
  使わず、相互作用を弱めるか温度を上げて極より下にとどまってください。

  .. code-block:: text

     eliashberg bond_channels (static): the static RPA denominator is past its pole in the spin channel: max_q eig[chibar S](q, i nu = 0) = 1.020004 >= 1 at q = (0.5, 0.5, 0). The conditioning guard refuses only within cond_tol of the pole, so the run continues, ...

- **拒否はせず、数値も変わりません。** ペアリング固有値\ :math:`\lambda`\ はそのまま報告され、
  ``eigen_converged``\ はチャネルの固有値が求まったかどうかだけを示し、\ ``flex_guard_policy``\ は関与しません。
  あるチャネルの指標が計算できない場合（入力が有限でない、固有値計算の失敗、またはアーカイブで
  逆変換の特異点\ :math:`\mu = -1`\ にある固有値）は、WARNING がそのことを述べます
  （\ ``... could not be computed ...``\ ）。単独の WARNING として、または別のチャネルが極を
  越えているときは極の WARNING の中で述べるので、出る WARNING は 1 回までです。計算はそのまま
  完了し、そのチャネルには極の来歴キーを書きません。
- **来歴は極を越えたときだけ書きます。** 極より下の計算は以前とまったく同じ出力ファイルを書きます。
  極を越えたときは次を書きます。

  .. list-table::
     :header-rows: 1
     :widths: 35 65

     * - キー
       - 内容
     * - ``rpa_past_pole``
       - ``true``\ （\ ``.npz``\ ファイルではブール値のスカラー\ ``True``\ ）
     * - ``rpa_pole_indicator_<channel>``
       - そのチャネルの\ :math:`\lambda_{\mathrm{RPA}}`\ （\ ``spin``\ と\ ``charge``\ 、
         スピン軌道経路では\ ``spinful``\ ）。有限の指標を持つチャネルは、極より下のものも含め
         すべて書きます
     * - ``rpa_pole_q_<channel>``
       - そのチャネルの最大を与える q（逆格子ベクトル単位）。テキストのヘッダでは
         ``(qx, qy, qz)``\ 、\ ``.npz``\ ファイルでは形状\ ``(3,)``\ の浮動小数点配列

  書き出し先は次の通りです。

  - 静的\ ``hwave_sc``\ のボンド計算（\ ``bond_channels = true``\ ）: ``eigenvalue.dat``\ の
    ``# key = value``\ 行、スピン軌道経路ではさらに\ ``gap.npz``\ のメンバー。
  - FLEX のボンドゲート: chiq アーカイブと\ ``longitudinal_bond.npz``\ の静的メンバー
    ``longitudinal_bond_rpa_past_pole``\ 、\ ``longitudinal_bond_rpa_pole_indicator_<channel>``\ 、
    ``longitudinal_bond_rpa_pole_q_<channel>``\ 。
  - プロセス内の\ ``longitudinal_bond_pairing``\ （再 dress する最終マップの指標）:
    ``eliashberg_bond_<type>.npz``\ と\ ``eigenvalue_bond_<type>.dat``\ の\ ``# key=value``\ ヘッダ行。
  - アーカイブに対する動的\ ``hwave_sc``\ のボンド計算: ``gap_dynamic.npz``\ と
    ``eigenvalue.dat``\ の\ ``# key=value``\ ヘッダ行。アーカイブは dress した
    :math:`\chi = [1 + s\bar\chi W]^{-1}\bar\chi`\ しか持たないため、指標は
    :math:`-s\,\chi W`\ の固有値\ :math:`\mu`\ （\ :math:`\mu = \lambda / (1 - \lambda)`\ ）から
    :math:`\lambda = \mu / (1 + \mu)`\ として復元します。
  - スピン軌道の動的\ ``hwave_sc``\ のボンド計算: ``gap_dynamic.npz``\ と
    ``eigenvalue.dat``\ の\ ``# key = value``\ 行。\ ``chi0q_mode = "calc"``\ では
    この計算自身のバブルの指標、\ ``"flex"``\ では FLEX の計算が記録した指標です
    （\ :ref:`sc_so_bond_dynamic`\ ）。

  サイト上の経路（ボンドチャネルなし）も同じキーを接頭辞なしで使います。\ :math:`\bar\chi`\ は
  サイト上のバブル\ :math:`\chi_0`\ 、バーテックスは\ :ref:`flex_stoner_divergence`\ のものです。

  - サイト上の FLEX: 最終反復について、dress した感受率のアーカイブ\ ``chiq_s``\ 、
    ``chiq_c``\ 、\ ``chiq``\ （\ :ref:`静的 RPA 極を越えた最終反復 <flex_onsite_rpa_pole>`\ ）。
  - FLEX のアーカイブに対する\ ``bond_channels``\ なしの\ ``hwave_sc``\ （\ ``chi0q_mode = "flex"``\ 、
    動的と静的）: ``eigenvalue.dat``\ （スピン軌道でない動的経路では\ ``# key=value``\ 行、
    それ以外は\ ``# key = value``\ 行）、\ ``gap_dynamic.npz``\ （動的）、スピン軌道の静的計算では
    ``gap.npz``\ 。スピン軌道でない静的計算の\ ``gap.dat``\ は変わりません。計算は FLEX が
    chiq アーカイブに記録したキーを報告します。指標は計算自身でも求めます。上のボンドの
    アーカイブと同様にアーカイブの dress した\ ``chiq_s``\ / ``chiq_c``\ と自身のスピン・電荷
    バーテックスから、スピン軌道ではアーカイブのバブル\ ``chi0q``\ と spinful バーテックスから
    求めます。記録されたキーが無いときは、求めた値を報告します。キーが無いのは、このチェック
    以前に書かれたアーカイブのほか、現在の FLEX 計算が極より下で終わった場合もです。そのとき
    FLEX 計算と異なる相互作用の\ ``hwave_sc``\ は、求めた値から極を報告することがあり、
    ``differs``\ の WARNING は出ません。両方あるときは、どちらかの値が正のチャネルについて
    比較し、値の差が\ :math:`10^{-8}\max(1, |\lambda_{\mathrm{recorded}}|)`\ 以下で q が同じなら
    一致とみなします。食い違うと両方の値を示す WARNING
    ``... differs from the one the FLEX run recorded ...``\ を出力し（よくある原因は FLEX 計算と
    異なる相互作用です）、記録された値を報告します。アーカイブが記録していないチャネルでも、
    求めた値が極を越えていれば、アーカイブに記録が無いという WARNING とともに報告します。
    ``chiq_s``\ と\ ``chiq_c``\ の記録が異なるとき（一方にしかキーが無い場合を含む）は WARNING を出して両者の和集合を使い、
    異なって記録されたチャネルには求めた値と一致する方を採ります。書き手のものでないブロック
    （\ ``spin`` / ``charge``\ またはスピン軌道経路の\ ``spinful``\ 以外のチャネル、q の無い
    指標やその逆、真でない\ ``rpa_past_pole``\ 、\ :math:`\ge 1`\ の指標が無い）は全体を無視し、
    WARNING ``... malformed ...``\ を出して値を求めます。
    縮約（\ ``calc_scheme = "reduced"``\ ）の多軌道アーカイブから求めた値は、電荷の指標とその q を
    誤ることがあります。アーカイブには密度対角以外のブロックが無く、その成分が 0 を与えるためです。
    存在しない極を報告することはありません。
  - ``chi0q_mode = "calc"``\ のスピン軌道の動的計算: 自身の裸のバブルから。

  WARNING は計算を名指しします: ``hwave_sc dynamic (chi0q_mode = flex, FLEX archives)``\ 、
  ``hwave_sc dynamic spin-orbital (chi0q_mode = flex|calc)``\ 、
  ``hwave_sc static (chi0q_mode = flex, FLEX archives)``\ 、
  ``hwave_sc static spin-orbital (chi0q_mode = flex)``\ 。\ ``chi0q_mode = "calc"``\ または
  ``"load"``\ の\ ``hwave_sc``\ （スピン軌道の動的計算を除く）と通常の RPA ソルバには
  このチェックはありません。

  ``hwave.results``\ はキーを\ ``meta``\ の\ ``rpa_past_pole``\ （True）と\ ``rpa_pole``\
  （\ ``{channel: {"indicator": float, "q": (qx, qy, qz)}}``\ ）として出します。

  - :func:`~hwave.results.read_pairing_eigenvalues`\ : チェックを持つすべての\ ``hwave_sc``\ の
    計算（ボンドとサイト上）。
  - :func:`~hwave.results.read_pairing_gap`\ : ``gap_dynamic.npz``\ とスピン軌道の\ ``gap.npz``\ から
    （\ ``gap.dat``\ からは読みません）。ギャップのファイルと固有値のファイルは一致しなければ
    なりません。
  - サイト上の FLEX 計算については\ :func:`~hwave.results.read_spin_charge`\ （\ ``chiq_s``\ と
    ``chiq_c``\ は一致しなければなりません）、スピン軌道のサイト上の FLEX 計算については
    :func:`~hwave.results.read_chiq`\ 。

  ボンドの FLEX アーカイブの接頭辞付きのキー（\ ``longitudinal_bond_*``\ 、
  ``longitudinal_bond.npz``\ ）は\ ``meta``\ に読み込みません。極より下とこのチェック以前の
  出力にはどちらのキーもなく、\ ``read_scf_status``\ はこれらを報告しません。例:

  .. code-block:: python

     import hwave.results as hr
     ev = hr.read_pairing_eigenvalues("input.toml")
     if ev.meta.get("rpa_past_pole", False):
         for ch, e in ev.meta["rpa_pole"].items():
             print(ch, e["indicator"], e["q"])    # q in [0, 1) per axis

  q は各軸\ :math:`n_i / N_i \in [0, 1)`\ で、\ ``CellShape / SubShape``\ の格子（の単位胞）の
  逆格子ベクトル単位です。\ :func:`~hwave.results.chi_peak`\ は\ :math:`[-1/2, 1/2)`\ で
  報告するので、ここでの\ :math:`q = 0.75`\ はそちらの\ :math:`-0.25`\ です。

**以前の出力の確認方法。** このチェック以前に書かれた出力には指標がありません。

- FLEX のボンド計算: 静的に dress した感受率\ ``longitudinal_bond_chi_s``\ /
  ``longitudinal_bond_chi_c``\ （chiq アーカイブ、形状\ ``(nvol, ND, ND)``\ ）は極より下では正です。
  ある q でそのどちらかのエルミート部が負の固有値を持つとき、そしてそのときに限り、
  最終マップは極を越えています。\ ``(ND, ND)``\ ブロック全体を使ってください。チャネル 0 の
  ブロック\ ``longitudinal_bond_chiq_*_static``\ は正のままのことがあります。

  .. code-block:: python

     import numpy as np
     z = np.load("chiq_s.npz")       # or the combined chiq archive
     for ch in ("s", "c"):
         chi = z["longitudinal_bond_chi_" + ch]
         h = 0.5 * (chi + np.swapaxes(chi.conj(), -1, -2))
         print(ch, "past the pole" if np.linalg.eigvalsh(h).min() < 0 else "below the pole")

  ``longitudinal_bond_cond_min_s``\ / ``_c``\ では両側を区別できません。そのアーカイブに対する
  ``hwave_sc``\ の動的計算は、アーカイブの状態を引き継ぎます。
- 静的\ ``hwave_sc``\ のボンド計算: ``eigenvalue.dat``\ と\ ``gap.npz``\ は感受率を持たないため、
  確認するにはこの版で計算し直す必要があります。
- サイト上の FLEX 計算: そのアーカイブに対して\ ``chi0q_mode = "flex"``\ の\ ``hwave_sc``\ を
  実行します（\ ``frequency = "dynamic"``\ または\ ``"static"``\ ）。記録されたキーが無ければ、
  アーカイブの感受率から指標を求め（上記）、極を越えていればキーを書きます。古い版の
  ``hwave_sc``\ の出力も同じ方法で計算し直してください。

.. _flex_bond_hf_tutorial:

Hartree-Fock 繰り込みとボンド分解チャネル（実験的機能）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``flex_hartree_fock = true``\ は全ての相互作用項の自己無撞着な Hartree-Fock
自己エネルギーを FLEX ループに加え、\ ``longitudinal_bond_channels = true``\ （前者が必須）
はゆらぎ部分をボンド分解した対基底の上で構築して、オフサイト
``CoulombInter`` / ``Hund`` / ``Ising``\ の交換交差を自己無撞着に取り込みます
（式と適用範囲は\ :ref:`flex_bond_hf`\ を参照）。いずれも\ ``calc_scheme = "general"``\ ・
スピンフリーのオプションです（\ ``enable_spin_orbital = true``\ では同じキーが
:ref:`flex_spin_orbital`\ のスピン軌道 FLEX を選び、ボンドチャネルと併用すると
:ref:`flex_so_bond_tutorial`\ の CPU 専用の経路になります。この節の以下はスピンフリーの
計算についての説明です）。ボンドチャネルには一様松原グリッドが必要です。ボンドチャネルを
使わない\ ``flex_hartree_fock = true``\ は IR 基底でも実行できますが、CPU のみです
（下記\ :ref:`IR 基底上の Hartree-Fock <flex_hf_ir_tutorial>`\ を参照）。一様グリッドでは、いずれも CPU に加えて
GPU（``gpu = true``\ 、CuPy 経由）でも実行できます。\ ``flex_hartree_fock = true``\
を単独で指定した場合は通常の FLEX の GPU 経路が使われます（下記\ ``gpu``\ の
項を参照）。\ ``longitudinal_bond_channels = true``\ （\ ``flex_hartree_fock = true``\
が前提）の場合は代わりに、ボンドバブル・ドレッシング・有効相互作用・自己
エネルギーの転送がすべて GPU 上で実行されます。Green 関数は反復をまたいで
デバイス上に置かれたままで、バブルもそこで組み立てられるため、バブルの
組み立てに関して1回のマップでホストへ渡るのはその結果（チャネル対ごとに
1ブロック）だけです。ドレッシングと自己エネルギーの転送は従来どおり
それぞれのデータ（有効相互作用の振動数バッチ、続いて縮約と静的スライス）を
やり取りします。ボンドのブロックストア（全振動数・全チャネル対のバブルと
有効相互作用）は、デバイスに収まる場合はデバイスメモリに置かれ
（\ ``longitudinal_bond_store = "auto"``\ 、デフォルト）、反復中にホストへ
渡ることはありません。収まらない場合はホストメモリに置かれ、振動数
バッチを1つずつ転送します。どちらになったかとその理由はログに出力されます。
バッチ幅はホスト側の上限（``longitudinal_bond_memory_cap_gb``\
）とデバイスの空きメモリの両方に照らして選ばれ、デバイス側の表には
``dressing``\ ・\ ``transport``\ と並んで\ ``bubble``\ の行が現れます
（``longitudinal_bond_freq_batch``\
を指定すると両方に優先し、いずれかを超えると拒否されます）。結果は丸め誤差の
範囲で CPU 実行と一致します。出力には\ ``longitudinal_bond_device``\ と
``longitudinal_bond_nb``\ が記録されます。GPU 上の\ ``"all"``\ はもはや
従来ほどのコストがかかりません（ガードの条件数バウンドをデバイス上で
計算し、バッチ最小値になり得るブロックのみをホストで厳密に分解する
ため、出力は全ブロック分解の場合と完全に一致したまま、コストはおよそ
半減します）。そのため本番運用でも\ ``"all"``\ を既定のまま使うのが
妥当です。さらに、デバイス上のバウンドだけで合格が証明できる振動数
バッチは一切分解しません（\ ``longitudinal_bond_guard_exact = "decide"``\ 、
デフォルト）。\ ``"static"``\ は縮約された診断のままであり、1 反復あたり
依然として約3倍高速なので、\ ``longitudinal_bond_guard_freqs = "all"``\
で一度検査した後に\ ``"static"``\ に切り替えるという従来の助言は、
スループットを重視する場合には引き続き有効です。
オンサイト\ ``U``\ と最近接\ ``V``\ を
持つ単一バンド正方格子の完全な入力例を示します（相互作用ファイルは
:ref:`相互作用入力 <Ch:Config_rpa>`\ の Wannier90 形式で、\ ``coulombinter.dat``\ には
4本のボンド\ ``(+-1, 0, 0)``\ ・\ ``(0, +-1, 0)``\ を列挙します）。ホッピングの値を
``-1.0``\ とすると、例えば\ ``U`` = 2、\ ``V`` = 0.25 で収束します（19 反復）。
``U`` = 4、\ ``V`` = 1 のような強い相互作用では、不安定性の近くで
``BondConditioningError``\ により停止します:

.. code-block:: toml

   [mode]
     mode = "FLEX"
     calc_scheme = "general"
   [mode.param]
     T = 0.02
     filling = 0.35
     CellShape = [16, 16, 1]
     SubShape = [1, 1, 1]
     Nmat = 2048
     mixing_scheme = "anderson"
     anderson_depth = 8
     Mix = 0.2
     EPS = 8
     flex_hartree_fock = true
     longitudinal_bond_channels = true
     # longitudinal_bond_memory_cap_gb = 8.0  # 推定値がこれを超えると実行前に拒否
     # longitudinal_bond_freq_batch = 64      # 振動数バッチの自動選択を上書き
     # longitudinal_bond_guard_freqs = "all"  # "static" ならゼロ振動数のみ特異値分解で検査
     # longitudinal_bond_output_full = true   # 動的 chi_s_w / chi_c_w のアーカイブ（ボンドバッファ2つ分のメモリ増）
     # longitudinal_bond_half_grid = true     # ボンドストアに nu >= 0 だけを保持（後述）
   [file.input]
     path_to_input = "."
   [file.input.interaction]
     path_to_input = "."
     Geometry = "geom.dat"
     Transfer = "transfer.dat"
     CoulombIntra = "coulombintra.dat"
     CoulombInter = "coulombinter.dat"
   [file.output]
     path_to_output = "output"
     sigma = "sigma"
     green = "green"
     chiq = "chiq"         # 静的な longitudinal_bond_* キーはここに書かれます
     # longitudinal_bond = "longitudinal_bond.npz"   # 動的アーカイブ（output_full のときのみ）
     energy = "energy.dat"

このような計算では\ ``[file.output] chiq``\ を指定してください。指定がないと、両チャネルの
静的ボンドキーが\ ``chiq_s.npz``\ に書き出されます。\ ``.npz``\ 拡張子のない出力名には、
他の\ ``.npz``\ 出力と同様に拡張子が付加されます。

*ボンドストアを半分にする。*\ ``longitudinal_bond_half_grid = true``\ とすると、
ボンドストアには非負のボソン振動数\ ``Nmat/2 + 1``\ 個だけを保持し、残りは
:math:`X(q, -\nu) = X(q, \nu)^\dagger`\ を用いて読み出す場所で再構成します。
このため、計算中にメモリ上に保持するボンドバッファ（\ ``longitudinal_bond_output_full``\ の
バッファを含む）はおよそ半分のメモリで済みます。ディスクに書き出すアーカイブは
全振動数を保持します。動的チャネルは結果の出力時に、1 チャネルずつ全振動数へ
展開されます。条件数ガードは引き続き全振動数を対象とし、
判定（拒否・警告・通過）と\ ``cond_min``\ は全振動数で計算したときと同じ
で、違反するブロックが一つだけなら同じ振動数と :math:`q`\ 点を示します
（複数のブロックが違反する場合は、バッチのまとめ方が異なるため最初に報告
される位置が異なることがあります）。時間反転対称性があり（実数の
ホッピングと相互作用。各写像で検査します）、\ ``longitudinal_bond_guard_freqs
= "all"``\ かつ\ ``flex_guard_policy = "refuse"``\ の場合は :math:`-\nu`\ の
スコアがすべて :math:`+\nu`\ のスコアでもあるので、最小スコアがしきい値に、
この対称性の検査の許容誤差（相対 :math:`10^{-12}`\ ）で判別できる範囲より近い
バッチを除き、保存した半分だけをドレスし検査します
（\ ``"warn"``\ と\ ``"static"``\ では常に全振動数を検査します）。CPU で、5 つのボンドチャネルを持つ 2 軌道
模型（16 x 16 メッシュ）では、\ ``Nmat = 64``\ でドレスが 2.1 秒から 1.1 秒に、
2 回の写像を含む計算全体が 2.9 秒から 1.7 秒になりました（\ ``Nmat = 128``\ では
それぞれ 4.1 秒から 2.2 秒、5.5 秒から 3.6 秒）。時間反転対称性が破れている
場合（複素ホッピング）は負の振動数を別に検査するため、ドレスの節約は 2 割
程度です（\ ``Nmat = 128``\ で 4.2 秒から 3.5 秒）。バブルと自己エネルギーの
輸送のコストは変わりません。結果は全振動数での計算と丸め誤差の範囲で
一致します。ガードの統計は保存した振動数だけを数え、出力には
``longitudinal_bond_half_grid = true``\ が記録されます。このオプションは
デフォルトでは無効です。プロセス内ペアリング（\ ``longitudinal_bond_pairing``\ ）にも
適用されます。ペアリングはストアの 2 つのスロット（バブルと、ペアリング
バーテックスを受け取るスロット）を残しますが、その両方が半分になります
（\ :ref:`ペアリングの節のメモリの表 <flex_bond_pairing_tutorial>`\ を参照）。
半分の格子で得たアーカイブは通常の全振動数アーカイブなので、従来どおり
``hwave_sc``\ で読めます。

計算は、分割状態の3つの残差が3反復連続で\ ``EPS``\ を下回ったときにのみ収束と
みなされます。ログには\ ``[pass k/3]``\ カウンタとともに残差が出力され、全ての
アーカイブに\ ``scf_converged``\ と最後の残差が記録されます（出力ファイルの説明を参照）。
``hf_density_error``\ は Hartree-Fock 密度が目標の充填にどれだけ閉じているかを示します。

*UHFk の平均場から始める。* 従来どおり UHFk の\ ``trans_mod``\ アーカイブを渡します
（``[file.input] trans_mod = "trans_mod.npz"``\ ）。\ ``flex_hartree_fock = true``\ では
平均場はバンドに折り込まれ **ず** 、静的自己エネルギーの初期値になるため、最初の反復は
UHFk 解から始まり、Hartree-Fock 項が二重に数えられることはありません。この使い方に
変換ツールは不要です。UHFk 解は常磁性（``2Sz = 0``\ 、等しいスピンブロック、スピン混合なし）
である必要があります。磁気秩序のある\ ``trans_mod``\ は拒否されます（Hartree-Fock FLEX は
スピンフリーのため）。\ ``SubShape``\ を使った UHFk 計算の\ ``trans_mod``\ は、元の格子の
並進対称性も保っている必要があります。

*以前の計算から再開する。* ``flex_hartree_fock = true``\ で出力された\ ``sigma.npz``\ は
分割成分を含み、そのまま新しい計算の初期値になります（``[file.input] sigma_init``\ 。
``flex_sigma_hermitian_projection``\ の射影のみが適用され、収束したアーカイブは丸め誤差の
範囲でしか変わりません。2つの計算で\ ``flex_hf_double_counting``\ の設定またはその基準が
異なる場合は、静的部分の基準が取り直されます。\ :ref:`flex_hf_double_counting_tutorial`\ を
参照）。
その場合は\ ``[file.input]``\ の\ ``trans_mod``\ と\ ``green_init``\ を削除（またはコメント
アウト）してください。アーカイブは既に静的部分を含むため、同時に平均場を渡すと拒否されます。
``flex_hartree_fock``\ なしの計算の\ ``sigma.npz``\ （や手作りの全自己エネルギー）は
初期値として拒否されるため、変換が必要です。その計算が平均場なしだった（静的部分が
化学ポテンシャルに吸収されていた）場合は\ ``--zero-static``\ を、UHFk のバンド修正から
始めていた場合は\ ``--uhfk-trans-mod``\ を使います::

   hwave_sigma_split total.npz seed.npz --zero-static
   hwave_sigma_split total.npz seed.npz --static static.npz
   hwave_sigma_split total.npz seed.npz --uhfk-trans-mod trans_mod.npz --bare-transfer transfer.dat

最後の形式は、UHFk の\ ``trans_mod``\ アーカイブと計算の裸の Transfer 入力から静的補正を
作ります（アーカイブをソルバーの規約で Fourier 変換し、裸の移動積分を引き、スピンフリーの
ブロックに縮約します）。\ ``SubShape``\ を使った UHFk 計算の\ ``trans_mod``\ は、状態が元の格子の
並進対称性を、（平均のオンサイトエネルギーを除いた）実空間の行列要素の最大値の\ :math:`10^{-3}`\ を
超えて破っている場合は拒否されます。それより小さい非対称性は警告を出したうえで無視します。
格子情報（\ ``uhfk_cellshape``\ 、\ ``uhfk_subshape``\ 、\ ``uhfk_spin_orbital``\ ）の
記録がない旧版の副格子ファイル（\ ``trans_mod_sublattice``\ を含むもの）では、
``enable_spin_orbital``\ を使わない計算と仮定して配列から\ ``SubShape``\ を求め、対称性を
確認する前に警告として表示します。複数当てはまる場合は、そのすべてに対して状態が対称である
必要があります。拒否された旧版のファイルは、現在の UHFk で書き直してください。
``--force``\ で既存の出力を上書きします。

変換ツールはまず全自己エネルギーを
:math:`[\Sigma(\mathbf{k}, i\omega_n) + \Sigma(\mathbf{k}, -i\omega_n)^\dagger]/2`
に対称化し、除去した相対偏差
:math:`\max|\Sigma(\mathbf{k}, i\omega_n) - \Sigma(\mathbf{k}, -i\omega_n)^\dagger|
/ \max|\Sigma|`\ をログに出力します。収束したアーカイブには丸め誤差しか含まれません。
射影なし（\ ``flex_sigma_hermitian_projection = false``\ 、または射影のないバージョン）で
裸の Stoner 不安定性を超えたコールドスタートから書き出したアーカイブには、ゆっくり減衰する
残差（\ :math:`10^{-5}`\ 程度が観測されています）が残ることがあり、対称化でこれを除去します。
しかし計算が、対称性の破れた非因果的な解（相対偏差\ :math:`\sim 0.3`\ 、
Stoner 因子が 1 を超え、\ :math:`\mathrm{Im}\,\Sigma(i\omega_n>0)`\ が正の固有値を持つ）に
**収束** してしまっている場合もあり、これはエルミートな問題の自己エネルギーではありません。
そのため偏差が\ ``--asymmetry-tol``\ （デフォルト\ :math:`10^{-3}`\ ）を超える場合は拒否します。
そのような計算は射影を有効にしてやり直してください。

**射影の導入以前に書き出したアーカイブ。** 裸の Stoner 不安定性を超えた計算の
``sigma.npz``\ （およびそこから導いた結果）は、次のコマンドで確認してください::

   hwave_sigma_split --check sigma.npz

相対偏差を表示し、\ ``--asymmetry-tol``\ を超える場合は終了ステータス 1 を返します。
``--check``\ が取るのは入力アーカイブ（と\ ``--asymmetry-tol``\ ）だけで、出力アーカイブや
変換用のオプションを付けるとエラーになります。\ ``--asymmetry-tol``\ は、\ ``--check``\ では
終了ステータスのしきい値、変換では拒否のしきい値になります::

   hwave_sigma_split --check sigma.npz --asymmetry-tol 1e-6
   hwave_sigma_split total.npz seed.npz --zero-static --asymmetry-tol 1e-4

射影なしの計算は、最終的な偏差が\ :math:`10^{-6}`\ を超えると終了時に警告し、
そのアーカイブを\ ``sigma_init``\ として読み込むと\ :math:`10^{-3}`\ を超える場合に警告します。

.. _flex_hf_ir_tutorial:

*IR 基底上の Hartree-Fock。* ``flex_hartree_fock = true``\ は、ボンドチャネルを使わない
スピンフリーの general FLEX であれば\ ``matsubara_basis = "ir"``\ とも併用できます:

.. code-block:: toml

   [mode]
     mode = "FLEX"
     calc_scheme = "general"
   [mode.param]
     T = 0.02
     filling = 0.35
     CellShape = [16, 16, 1]
     SubShape = [1, 1, 1]
     Nmat = 2048                 # 密評価した出力ファイルのグリッド
     flex_hartree_fock = true
     matsubara_basis = "ir"
     # ir_wmax = 20.0            # 省略可: バンド幅（自動推定あり）
     # ir_tol = 1e-8             # 省略可: 基底の打ち切り精度

このときゆらぎ部分（バブルと\ :math:`\Sigma_{\rm fluct}`\ ）と Green 関数はスパースな
IR ノード上に置かれ、静的部分\ :math:`\Sigma_{\rm HF}[\rho]`\ は IR 基底上で評価した
等時刻密度\ :math:`\rho_{ab}(r)`\ から作られます。一様グリッドの計算がボンドチャネルなしで
受け付ける相互作用項はすべて受け付けます（オンサイト項と、オフサイトの\ ``CoulombInter``\ 、
``Hund``\ 、\ ``Ising``\ 、実数の\ ``PairLift``\ ）。オフサイトの\ ``Exchange``\ と
``PairHop``\ には引き続き\ ``longitudinal_bond_channels = true``\ 、したがって一様グリッドが
必要です。次の組み合わせは起動時に、それぞれ専用のメッセージで拒否されます:
``longitudinal_bond_channels = true``\ 、\ ``enable_spin_orbital = true``\ 、
副格子（1 より大きい成分を持つ\ ``SubShape``\ 。省略した\ ``SubShape``\ は\ ``CellShape``\ と
等しくなるので、\ ``CellShape``\ と同じ個数の 1 を並べて\ ``SubShape = [1, 1, 1]``\ のように
指定してください）、\ ``gpu = true``\ 、スピンフリーの\ ``Extern``\ 場、
スピン分解した（9列の）\ ``Transfer``\ 。UHFk の平均場（\ ``trans_mod``\ /
``green_init``\ ）は一様グリッドと同様に静的自己エネルギーの初期値として受け付けます。

- *精度。* 等時刻密度は静的ハミルトニアン（バンドと\ :math:`\Sigma_{\rm static}`\ ）の
  Green 関数を基準として評価し、基準の寄与は厳密に扱うため、IR フィットを通るのは
  ゆらぎ部分だけです。振動数に依存しない自己エネルギーに対して密度は厳密で、
  それ以外の場合の誤差は\ ``ir_tol``\ の数倍程度です。化学ポテンシャルの探索と粒子数も
  同じ評価を使います。すべての IR 計算と同様に、\ ``ir_wmax``\ はドレスドスペクトルを
  覆う必要があります。
- *収束。* 残差は IR ノード上で各ノードを等しい重みとして測るため、同じ\ ``EPS``\ でも
  一様グリッドとは基準が異なります（数値を一対一には比べられません）。
- *出力。* ``write_densified = true``\ （デフォルト）では\ ``sigma_fluct``\ 、
  ``green``\ 、感受率を\ ``Nmat``\ グリッドへ密評価し、\ ``sigma_static``\ は
  （振動数に依存しないので）そのまま書き出し、\ ``sigma``\ は\ ``sigma_static``\ と
  密評価した\ ``sigma_fluct``\ の和です。通常の IR 計算と異なり、この計算の後もソルバー
  オブジェクトはノード上の状態を保持します（\ ``solver.sigma``\ 、\ ``green_kw``\ 、
  ``chi_*``\ 属性は IR ノード上のまま）。密評価されるのはファイルだけです。
  ``write_densified = false``\ ではファイルもノード上のままで、\ ``sigma.npz``\ は
  ``sigma_convention = "split"``\ 、形状\ ``(1, 1, nvol, n, n)``\ の\ ``sigma_static``\ 、
  フェルミオンノード上の\ ``sigma_fluct``\ と\ ``sigma``\ 、および IR メタデータを持ちます。
- *再開。* 分割アーカイブ（\ ``sigma_convention = "split"``\ ）は、一様グリッドで
  書き出したものでも IR ノード上で書き出したものでも、どのノード集合（別の温度や別の
  IR パラメータ）のものでも初期値にできます。\ ``sigma_static``\ は厳密にそのまま
  引き継ぎ、新しいノードへ再フィットするのは\ ``sigma_fluct``\ だけです。IR ネイティブの
  アーカイブは書き出した計算の基底で、一様グリッドのアーカイブ（\ ``Nmat``\ は計算と
  一致する必要があります）は一様グリッドからフィットします。このフィットには
  ``sigma_init_on_error``\ が適用され、\ ``"zero"``\ ではゆらぎ部分をゼロから始め、
  静的部分は保持します。合計（非分割）アーカイブは一様グリッドと同様に拒否されます。
  ``hwave_sigma_split``\ で変換してください。このツールは IR ネイティブの合計アーカイブも
  受け付けます（出力は IR ノードとメタデータを保持します）。\ ``hwave_tsweep``\ はこの
  ような段をつなぎ、中断したスイープを再開できます。

  .. note::

     再フィットされるのは\ ``sigma_fluct``\ だけなので、振動数に依存しない部分は
     ``sigma_static``\ に置いてください。別のノード集合で IR ネイティブの初期値を使う場合、
     ``sigma_fluct``\ の中に残った定数（例えば静的部分のあった計算の IR ネイティブ合計に
     ``hwave_sigma_split --zero-static``\ を適用した場合）は検出できません。フィットは
     ノード上で厳密ですが、定数は IR 基底の外にあり、正しく引き継がれません。そのような
     部分は\ ``hwave_sigma_split --static static.npz``\ 、UHFk の平均場であれば
     ``--uhfk-trans-mod trans_mod.npz --bare-transfer transfer.dat``\ で
     ``sigma_static``\ に置いてください。\ ``flex_hartree_fock``\ を使わない通常の IR
     FLEX 計算には静的部分がない（1次は化学ポテンシャルに吸収される）ため、その IR
     ネイティブ合計には\ ``--zero-static``\ を安全に使えます。密評価した（一様グリッドの）
     アーカイブはこの問題の対象外です。一様グリッドからのフィットは残差を報告するので、
     そのような定数が検出されます。

- *下流。* 密評価したファイルは\ ``chi0q_mode = "flex"``\ の\ ``hwave_sc``\ に、静的・
  動的のどちらでも（動的はどちらの松原基底でも）渡せ、\ ``hwave.results``\ のリーダーは
  分割アーカイブを一様グリッドのものと同様に読みます。IR ネイティブのファイルを渡せるのは
  ``[eliashberg] matsubara_basis = "ir"``\ の動的\ ``hwave_sc``\ だけです。ファイルには
  FLEX の基底のノードしかないため、\ ``[mode.param]``\ と\ ``[eliashberg]``\ に同じ
  ``ir_wmax``\ と\ ``ir_tol``\ を明示的に指定してください（または FLEX のログの
  ``IR: auto ir_wmax = ...``\ の値を写してください）。静的\ ``hwave_sc``\ と
  ``hwave.results``\ は、すべての IR ネイティブファイルと同様にこれを拒否します。
- *ir_wmax の選び方。* 自動推定値は Hartree-Fock 項がバンドをずらす前の裸のバンドと
  相互作用スケールから作られるため、自己無撞着なスペクトルには小さすぎることがあります。
  試験的な温度で計算し、ログに係数減衰の警告
  （\ ``IR coefficient tail of sigma_fluct is not decaying``\ ）が出ていないか確認して、
  本計算では\ ``ir_wmax``\ を明示的に指定してください。

**スピン感受率** :math:`\chi_s(\mathbf{q}, i\nu_0)`:

.. figure:: ../sample/1orb/chi_s.png
   :width: 60%
   :align: center

   ハーフフィリングにおける1軌道Hubbardモデルの静的スピン感受率
   :math:`\chi_s(\mathbf{q})`\ 。
   :math:`\mathbf{Q} = (\pi, \pi)`\ のピークはフェルミ面の
   ネスティングに起因する強い反強磁性スピンゆらぎを示しています。

**自己エネルギー** :math:`\mathrm{Im}\,\Sigma(\mathbf{k}, i\omega_0)`:

.. figure:: ../sample/1orb/sigma_kspace.png
   :width: 60%
   :align: center

   最低松原周波数における自己エネルギーの虚部。
   k依存性はスピンゆらぎによる準粒子の散乱を反映しており、
   反強磁性ホットスポット付近でより強いダンピングを示します。

**自己エネルギーの周波数依存性**:

.. figure:: ../sample/1orb/sigma_matsubara.png
   :width: 80%
   :align: center

   選択されたk点での自己エネルギーの周波数依存性。
   虚部\ :math:`\mathrm{Im}\,\Sigma(i\omega_n) < 0`\ は
   準粒子のダンピングを示し、高周波数での
   :math:`1/\omega_n`\ テイルはフェルミ液体的振る舞いを示します。


.. _flex_hf_double_counting_tutorial:

Hartree-Fock 項の二重計数補正
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

密度汎関数計算から得たバンドは、電子間相互作用の平均場を既に含んでいます。
``flex_hartree_fock = true``\ の計算はその上に Hartree-Fock 自己エネルギーの全体を加える
ので、相互作用のその部分が二重に数えられます。多軌道模型では、これによって軌道どうしの
相対的な準位がずれ、軌道の占有数やフェルミ面が変わることがあります（すべての軌道に共通の
ずれは、フィリング一定のもとで化学ポテンシャルに吸収されます）。
``flex_hf_double_counting``\ は、Hartree-Fock の基準を差し引くキーです。

.. code-block:: toml

   [mode]
     mode = "FLEX"
     calc_scheme = "general"
   [mode.param]
     T = 0.02
     filling = 0.35
     CellShape = [16, 16, 1]
     SubShape = [1, 1, 1]
     Nmat = 1024
     flex_hartree_fock = true
     flex_hf_double_counting = "fll_noninteracting"   # デフォルトは "none"

このとき自己エネルギーの静的部分は

.. math::

   \Sigma_{\rm static}(\mathbf{k}) =
   \Sigma_{\rm HF}[\rho[G]](\mathbf{k}) - \Sigma_{\rm HF}[\rho_0](\mathbf{k})

になります。どちらの項も計算のすべての相互作用項を含み、同じ方法で組み立てられます。
:math:`\rho[G]`\ はドレスドグリーン関数の等時刻密度で、反復ごとに更新されます。
:math:`\rho_0`\ は最初の反復の前に一度だけ計算されます。ゆらぎの部分
:math:`\Sigma_{\rm fluct}`\ に対する補正はありません。このキーは、一様格子と IR 基底、
``longitudinal_bond_channels = true``\ 、\ ``enable_spin_orbital = true``\ のいずれでも
使えます。デフォルトの\ ``"none"``\ では何も変わりません。

*基準の密度。*  :math:`\rho_0`\ は、入力の裸のバンド\ :math:`H_0(\mathbf{k})`\ の
:math:`T = 0`\ の密度行列です。

- 計算のフィリングで求めます。フェルミ準位が縮退した準位の組の中にある場合
  （およそ\ :math:`10^{-10}`\ 以内で等しい準位）、その組に残る電子は組の状態に等しく
  分配されるので、\ :math:`\rho_0`\ が特定の状態だけを選ぶことはありません。
- ``calc_mu = false``\ では、代わりに与えられた\ ``mu``\ で求めます。\ ``mu``\ より下の
  準位は満たされ、\ ``mu``\ にある準位は半分だけ満たされます。このときの電子数は裸の
  バンドのもので、相互作用を含む解の電子数ではありません。
- 計算の\ :math:`\mathbf{k}`\ メッシュ（\ ``CellShape``\ ）上で評価するため、メッシュに
  依存します。粗いメッシュの金属で特に目立ちます。\ ``CellShape``\ に対する収束を確認し、
  計算どうしは同じメッシュで比べてください。
- :math:`H_0`\ は、\ ``Extern``\ （ゼーマン）磁場を与えた場合はそれを含みます。
  オンサイトの\ ``Transfer``\ の行として書いた磁場も同じです。Hartree-Fock FLEX が磁場を
  受け付けるのはスピンフルな計算、つまり\ ``enable_spin_orbital = true``\ の計算か、
  スピンに依存するスピン分解した（9列の）\ ``Transfer``\ の計算だけです。このとき
  :math:`\rho_0`\ は磁場で偏極しているので、磁場応答の1次の Hartree-Fock 増強の一部が
  取り除かれます。補正なしの計算と比べるときは注意してください。

ログには基準が1行で出力されます::

   flex_hf_double_counting = fll_noninteracting: T = 0 reference mu0 = ..., N0 = ..., max|Sigma_HF[rho0]| = ...

*結果の読み方。*  ``sigma.npz``\ には差し引いた行列が保存されるので、Hartree-Fock
自己エネルギーの全体は、収束した計算では :math:`\Sigma_{\rm HF}[\rho[G]]` =
``sigma_static + sigma_hf_dc``\ で復元できます。

.. code-block:: python

   import numpy as np
   d = np.load("output/sigma.npz")
   print(d["hf_double_counting"], d["hf_dc_mu0"], d["hf_dc_n0"])
   sigma_hf = d["sigma_static"] + d["sigma_hf_dc"]    # (1, 1, nvol, n, n)

メンバーの一覧は\ :ref:`sigma.npz <flex_sigma_npz>`\ にあります。これらのないファイルは、
補正なしで書き出されたものです。収束していない計算では、この和は最後の反復で混合した
Hartree-Fock の部分であり、最後のグリーン関数から求めたものとは異なることがあります。

*初期値。*  スピンフリーの計算は、静的自己エネルギーの初期値を\ ``sigma_init``\ 、
``trans_mod``\ 、\ ``green_init``\ のいずれかから受け取り、それを自分の基準に合わせます
（スピンフルな計算、つまり\ ``enable_spin_orbital = true``\ の計算と、スピンに依存する
9列の\ ``Transfer``\ の計算は、どの初期値も受け付けません）。

- ``sigma_init``: ファイルに記録された行列があればそれを足し、新しい計算の行列があれば
  それを引きます。したがって、補正ありで書き出したファイルを補正なしの計算の初期値に
  することも、その逆もできます。基準の変更（たとえばフィリングの変更）にも対応します。
  変わるのは静的部分だけで、そのときログに\ ``seed: static part re-referenced from double
  counting ... to ...``\ と出ます。
- ``trans_mod``\ と\ ``green_init``: 平均場は基準を持たないので、そこから
  :math:`\Sigma_{\rm HF}[\rho_0]`\ を引きます。
- ``sigma_init_on_error = "zero"``\ が働くのは IR 基底の計算で、ゆらぎの部分を計算の
  ノードへフィットした結果が拒否された場合だけです。そのときゆらぎの部分はゼロから
  始まり、基準を合わせた静的部分は残ります。
- ``hwave_sigma_split total.npz seed.npz --static static.npz``\ は、\ ``static.npz``\ の
  メンバーを新しい初期値ファイルに写すので、静的部分の元のファイルと同じように扱われます。
  ``--zero-static``\ と\ ``--uhfk-trans-mod``\ で作ったファイルはこれらのメンバーを一つも
  持たず、補正なしとして扱われます。
- ``flex_hartree_fock``\ を使わない計算に補正ありのファイルを与えると、ほかの分割形式の
  ファイルと同じく、そのファイルの全自己エネルギーから始まります。影響を受けるのは
  出発点だけです。

この4つのメンバーは一組です。次のファイルは拒否されます。一部のメンバーしかないファイル、
不正なメンバー（型や形状の誤り、有限でない値、未知の方式）を持つファイル、方式
``"none"``\ と一緒にほかのメンバーを持つファイル、対応する\ ``sigma_static``\ がない
ファイルです。


.. _flex_so_bond_tutorial:

ボンドチャネル付きのスピン軌道 FLEX（実験的機能）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

:ref:`flex_spin_orbital`\ のスピン軌道 FLEX が受け付けるのは、オンサイトおよびセル内の
相互作用だけです。\ ``longitudinal_bond_channels = true``\ はこの制限を外します。
すべての相互作用型のオフサイトの行を受け付け、各行の交換交差はその行を宣言した
ボンドの上に作用します。このときゆらぎ部分は、スピン軌道\ ``hwave_sc``\ のボンド経路
（\ :ref:`sc_so_bond_static`\ ）と同じ（スピン軌道の対）\ :math:`\times`\ （ボンド）基底の上で
総和されます。\ :math:`B`\ 個のボンドチャネル（チャネル 0 がオンサイト点、続いて
オフサイトの変位。反転について閉じています）により、物理軌道数\ :math:`N`\ に対して
``ND = B (2N)^2``\ 個のスロットになります。式は\ :ref:`flex_spin_orbital`\ にあります。

*名前について。* キーは非スピン軌道のボンド FLEX（\ :ref:`flex_bond_hf_tutorial`\ ）と
同じです。スピン軌道モードには縦・横の分離がなく、ボンドチャネルは電荷・縦スピン・
横スピンを同時に担う1つのスピンフルなチャネルに属します。"longitudinal" は歴史的な
名前であり、各計算は INFO レベルで1回そのことを記録します::

   longitudinal_bond_channels with enable_spin_orbital: bond channels of the single spinful channel; 'longitudinal' is historical

入力
""""

計算には次の5つのフラグがすべて必要です。\ ``[mode]``\ の\ ``mode = "FLEX"``\ 、
``enable_spin_orbital = true``\ 、\ ``calc_scheme = "general"``\ と、
``[mode.param]``\ の\ ``flex_hartree_fock = true``\ 、
``longitudinal_bond_channels = true``\ です。入力ファイルはスピン軌道の規約に従います
（Geometry の\ ``norb``\ は\ :math:`2N`\ 、Transfer はインターリーブしたスピン軌道
インデックス、相互作用ファイルと Extern は物理軌道インデックス。\ :ref:`Ch:Config_rpa`\ を
参照）。正方格子上の物理軌道1つ、オンサイトの\ ``U``\ 、最近接の\ ``V``
（\ ``coulombinter.dat``\ に4本のボンド\ ``(+-1, 0, 0)``\ 、\ ``(0, +-1, 0)``\ を記載）、
必要なら Extern ファイルによる Zeeman 場をもつ完全な入力例です。ホッピングの値を
``-1.0``\ とすると、例えば\ ``U`` = 2、\ ``V`` = 0.25 で収束します（磁場なしで 17 反復）。
``U`` = 4、\ ``V`` = 1 では\ ``BondConditioningError``\ により停止します。

.. code-block:: toml

   [mode]
     mode = "FLEX"
     enable_spin_orbital = true
     calc_scheme = "general"
   [mode.param]
     T = 0.05
     filling = 0.4
     CellShape = [16, 16, 1]
     SubShape = [1, 1, 1]
     Nmat = 512
     mixing_scheme = "anderson"
     anderson_depth = 8
     Mix = 0.2
     EPS = 8
     flex_hartree_fock = true
     longitudinal_bond_channels = true
     # so_bond_layout = "auto"                 # デフォルト。"dense" で密なレイアウトを強制
     # longitudinal_bond_memory_cap_gb = 32.0  # GiB。未指定: 利用可能メモリの 0.8 倍
     # longitudinal_bond_freq_batch = 8        # 未指定: 16, 8, 4, 2, 1 のうち収まる最大の値
     # longitudinal_bond_cond_tol = 1.0e-3     # ドレッシングの条件スコアの下限（デフォルト）
     # gpu = true                              # GPU で実行。下の「GPU での実行」を参照
     # coeff_extern = 1.0                      # 下の Extern ファイルと併用
   [file.input]
     path_to_input = "."
   [file.input.interaction]
     path_to_input = "."
     Geometry = "geom.dat"
     Transfer = "transfer.dat"
     CoulombIntra = "coulombintra.dat"
     CoulombInter = "coulombinter.dat"
     # Extern = "extern.dat"
   [file.output]
     path_to_output = "output"
     sigma = "sigma"
     green = "green"
     chi0q = "chi0q"
     chiq = "chiq"
     energy = "energy.dat"

キーと値は大文字・小文字を区別せずに読まれます。受け付ける相互作用は
``CoulombIntra``\ 、\ ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``\ 、\ ``Exchange``\ 、
``PairHop``\ 、\ ``PairLift``\ で、オンサイトでもオフサイトでも構いません。
``PairHop``\ の係数は複素数でも構いません。\ :math:`+\mathbf{R}`\ の行が\ :math:`v`\ を、
:math:`-\mathbf{R}`\ の行が\ :math:`v^*`\ を持ちます。それ以外の型の虚部は拒否されます。
オフサイトの\ ``PairLift``\ はボンド頂点に含まれ、計算は INFO レベルで次を記録します::

   off-site PairLift is included in the spin-orbital bond vertex (the non-spin-orbital bond paths omit it: it has no spin/charge content)

オフサイトの行が1つもなければ\ :math:`B = 1`\ です。この計算も受け付けられ、
オンサイトのスピン軌道 FLEX を丸め誤差の範囲で再現します。次が記録されます::

   spin-orbital bond FLEX: no off-site row; the bond machinery runs with the on-site channel only (B = 1).

``longitudinal_bond_channels = true``\ がなければオフサイトの行は拒否され、
メッセージがこのキーを示します::

   [mode] enable_spin_orbital = true (FLEX) supports on-site and in-cell interactions only without the bond channels (the antisymmetrized spinful vertex carries the on-site exchange crossing only); the off-site '<type>' declaration at irvec=<R>, orbvec=<ab> is refused; set [mode.param] longitudinal_bond_channels = true to resolve their exchange exactly.

厳密な部分
""""""""""

- **1次。** :math:`\Sigma_{\rm HF}[G]`\ は、オンサイト・オフサイトのすべての相互作用の
  行の自己無撞着な Hartree-Fock 項（Fock 項を含む）で、全スピン軌道密度（スピン
  非対角ブロックを含む）で評価されます。
- **2次。** すべての行の2次の直接ダイアグラムと交換ダイアグラム（オフサイトの交換を
  含む）。ボンド頂点\ :math:`\Gamma_B`\ は反対称化されているので、
  :math:`\tfrac{1}{2}\Gamma_B\bar\chi_B\Gamma_B`\ の項が両方を生成します。別個の2次
  カーネルも SU(2) の仮定も使いません。
- **3次以上。** ボンド分解したスピンフルチャネルの ring 級数
  :math:`\chi_B = [1 + \bar\chi_B\Gamma_B]^{-1}\bar\chi_B`\ を、すべてのボソン振動数で
  求めます。\ :math:`W = P_B[\Gamma_B(\chi_B - \tfrac{1}{2}\bar\chi_B)\Gamma_B]`\ です。
  SU(2) 極限（スピンに依存しないホッピングと、すべてのボンド上でスピン回転不変な
  相互作用）では、非スピン軌道のボンド FLEX（\ :ref:`flex_bond_hf`\ ）を再現します。
  自己エネルギーは非スピン軌道の自己エネルギーとスピンの単位行列の積になり、
  スピン軌道の感受率は非スピン軌道の電荷・縦スピン・横スピンのチャネルに射影されます。
  スピン回転不変性がない場合、横チャネルはオンサイトのスピン軌道 FLEX と同じく
  それ自身の頂点で総和されます。

実装の独立な参照は、Hartree-Fock 項の独立な Wick 縮約の評価、\ :math:`B = 1`\ での
オンサイトのスピン軌道 FLEX、SU(2) 極限での非スピン軌道のボンド FLEX（1軌道と2軌道、
収束解まで）です。これに加えて、1回の写像が、検証済みのバブル・\ :math:`P_B`\ ・
自己エネルギーの輸送とドレッシングの明示的な線形方程式の解法からテスト側で組み立てた
結果と一致し（\ :math:`\le 10^{-12}`\ ）、2つのレイアウトが互いに一致します。

キー
""""

非スピン軌道 FLEX のボンドのキーは、意味を持つ範囲で適用されます。

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - キー
     - スピン軌道モードでの扱い
   * - ``longitudinal_bond_channels``
     - ``true``\ でこの経路を選びます（\ ``enable_spin_orbital = true``\ 、
       ``flex_hartree_fock = true``\ 、\ ``calc_scheme = "general"``\ と併用）
   * - ``so_bond_layout``
     - ``"auto"``\ （デフォルト）または\ ``"dense"``\ 。下の「レイアウト」を参照
   * - ``longitudinal_bond_memory_cap_gb``
     - 受け入れ判定のホストメモリ上限。スピン軌道での意味を持ちます（下の
       「メモリ」を参照）。未指定は利用可能メモリの\ ``0.8``\ 倍（非スピン軌道 FLEX の
       ``8.0``\ GiB ではありません）
   * - ``longitudinal_bond_freq_batch``
     - ドレッシングの振動数バッチ（\ ``[1, Nmat]``\ の整数）。未指定なら 16、8、4、2、1
       のうち上限に収まる最大の値
   * - ``longitudinal_bond_max_shells``
     - 先頭のシェルだけを残します。ゼロでない結合をもつシェルを落とすカットオフは
       拒否されるので、取り除けるのは結合ゼロで宣言されたシェルだけです。小さいが
       ゼロでない結合のシェルを外すには、相互作用ファイルでその行を省く（またはゼロに
       する）必要があります
   * - ``longitudinal_bond_cond_tol``
     - ドレッシングの条件スコア（逆条件数）の下限。すべての\ :math:`(q, i\nu)`\ での
       :math:`\hat I + \bar\chi_B\Gamma_B`\ の\ :math:`\sigma_{\min}/\sigma_{\max}`\ です
       （デフォルト\ ``1.0e-3``\ ）
   * - ``gpu``
     - ``true``\ で GPU 上で計算します。\ :ref:`flex_so_bond_gpu`\ を参照
   * - ``gpu_required``
     - ``gpu = true``\ のとき、\ ``true``\ で、ホストで計算することになる計算（使える GPU が
       ない、またはボンド FLEX がデバイスに収まらない）を拒否します。\ :ref:`flex_so_bond_gpu`\ を参照
   * - ``longitudinal_bond_store``
     - GPU でのボンドのストアの置き場所。\ ``"auto"``\ （デフォルト）、\ ``"host"``\ 、
       ``"device"``\ （\ ``gpu = true``\ が必要）。\ :ref:`flex_so_bond_gpu`\ を参照。
       GPU を使わないときストアはホストメモリに置かれます
   * - ``longitudinal_bond_guard_freqs``
     - ``"all"``\ のみ（デフォルト）
   * - ``longitudinal_bond_guard_exact``
     - ``"decide"``\ （デフォルト）または\ ``"always"``\ 。デバイスで計算する計算の
       ガードがブロックを厳密に分解するタイミングを指定します。
       :ref:`flex_so_bond_gpu`\ を参照。ホストで計算する計算では効果なし（INFO を1行
       出します）
   * - ``longitudinal_bond_pairing``
     - ``"none"``\ のみ（デフォルト）
   * - ``longitudinal_bond_output_full``
     - ``true``\ で最終 Green 関数のスピン軌道ボンドアーカイブ（スキーマ 4）を
       書き出します。\ :ref:`flex_so_bond_archive`\ を参照
   * - ``longitudinal_bond_output_layout``
     - ``"npz"``\ または\ ``"sidecar"``\ （大文字小文字を区別しません）。未指定なら
       自動で選ばれます（小配列の上限を超えるメンバーがなければ単一ファイル）。
       :ref:`flex_so_bond_archive`\ を参照
   * - ``longitudinal_bond_half_grid``
     - すべてのスピン軌道計算と同じく拒否

拒否のメッセージは設定と理由を示します。先頭の
``[mode] enable_spin_orbital = true with [mode.param] longitudinal_bond_channels = true (FLEX)``
を以下\ ``<head>``\ と書きます。

- ``"none"``\ 以外の\ ``longitudinal_bond_pairing``\ : ``<head> does not run
  the in-process pairing in this version (it arrives in a later version);
  remove longitudinal_bond_pairing.``
- ``longitudinal_bond_guard_freqs = "static"``\ : ``<head> guards every
  bosonic frequency (exactly on the host, with the conditioning interval on
  the device); remove longitudinal_bond_guard_freqs or set it to "all".``

GPU の設定の拒否は\ :ref:`flex_so_bond_gpu`\ にまとめています。
次の1つの設定は WARNING 付きで受け付けます。

- ``flex_guard_policy = "warn"``\ : ``<head>: flex_guard_policy = "warn"
  relaxes the density guard only; the bond dressing guard refuses a
  near-singular block (lower longitudinal_bond_cond_tol to admit it).``
  ドレッシングの分母が\ ``longitudinal_bond_cond_tol``\ を下回ると計算は止まり、
  メッセージは\ ``(remedy: lower [mode.param] longitudinal_bond_cond_tol, a
  finite number in (0, 1), default 1.0e-3; the dressing guard is not relaxed by
  flex_guard_policy)``\ で終わります。

``enable_spin_orbital = true``\ と\ ``longitudinal_bond_channels = true``\ の両方が
そろっていないときに\ ``so_bond_layout``\ を指定すると、WARNING 付きで無視されます。

.. _flex_so_bond_layout:

レイアウト
""""""""""

ボンドの量（\ :math:`\Gamma_B`\ 、\ :math:`\bar\chi_B`\ 、\ :math:`W`\ ）は、\ ``hwave_sc``\ の
ボンド経路（\ :ref:`sc_so_bond_static`\ の「レイアウト」）と同じ2つのレイアウトの
どちらかで保持されます。入力が\ :math:`S_z`\ を保存するときは\ ``"sz_packed"``\
（対\ :math:`S_z`\ セクターのブロックだけ。密な成分数の\ :math:`6/16`\ ）、それ以外は
``"dense"``\ です。\ ``so_bond_layout = "auto"``\ が選び、\ ``"dense"``\ は密な
レイアウトを強制します。\ ``"sz_packed"``\ は強制できません。理由は INFO レベルで
記録され、次のいずれかです::

   so bond layout: sz_packed (S_z conserved: no spin-flip transfer, no S_z-changing interaction)
   so bond layout: dense (reason: forced by so_bond_layout = "dense")
   so bond layout: dense (reason: spin-flip transfer entry R=(<Rx>, <Ry>, <Rz>) (<i>, <j>) = <value>)
   so bond layout: dense (reason: PairLift declared)

選択は厳密です。\ ``1e-14``\ のスピン反転の Transfer 成分でも密なレイアウトが選ばれます。
結果はそのような成分について連続ですが、メモリの見積もり（とコスト）は、成分が
ちょうどゼロのときとゼロでないときの間で約\ :math:`16/6`\ 倍跳びます。Wannier 計算から
作った Transfer ファイルには\ ``1e-15``\ 程度の数値的なスピン反転成分が含まれることが
多く、それらは密なレイアウトを選びます。ログのレイアウトの行を確認し、\ :math:`S_z`\ が
物理的に保存されるときはそれらの成分をゼロにしてください。Extern 場
（\ :math:`\sigma^z`\ ）は\ :math:`S_z`\ を保存するので、スピン依存性が（Extern による）
縦の Zeeman 場だけの模型はパックされます。2つのレイアウトは丸め誤差の範囲で同じ結果を与えます。入力が
:math:`S_z`\ を保存するときは（どちらのレイアウトでも）、Green 関数の逆行列も
セクターごとに求めます。

.. _flex_so_bond_memory:

メモリ
""""""

計算の受け入れ判定は、Green 関数やボンドの配列を作る前に1回だけ行われ、受け入れた
計算が後でメモリを理由に拒否されることはありません（ドレッシングのガードが止めることは
あります）。ただし GPU では、ストアの確保がメモリ不足で失敗した後の受け入れ直しが計算を
拒否することがあります（\ :ref:`flex_so_bond_gpu`\ の「メモリ不足」）。\ ``gpu = true``\ では、受け入れ判定はバックエンドが決まるまで待ち、
デバイスメモリも検査します（下の「デバイスメモリ」と\ :ref:`flex_so_bond_gpu`\ ）。見積もりは最大のフェーズ合計（計算全体で常駐する配列と、1つのフェーズの
配列の和）の\ :math:`1.25`\ 倍です。以下の大きさの単位はバイトで、16 は complex128 の
1成分のバイト数です。最大の配列は
ストアのスロット\ :math:`\bar\chi_B`\ （\ :math:`W`\ はその上にそのまま書き込まれます）で、
密なレイアウトで\ ``16 Nmat nvol ND^2``\ バイト、パックでその\ :math:`6/16`\ です。その他の
行は、ドレッシングのバッチ（\ ``7 x 16 nb nvol ND^2``\ ）と極の指標のための静的スライスの
コピー（\ ``pole_slice = 2 x 16 nvol ND^2``\ ）、W への変換（\ ``4 x 16 nb nvol ND^2``\ 。
この3つはパックで同じ\ :math:`6/16`\ 倍になります）、シフトごとのバブルの作業領域
（\ ``16 nvol (3 Nmat P^2 + 3 Nmat P + 8 P)``\ 、\ ``P = (2N)^2``\ 。両レイアウトで同じ）、
自己エネルギーの輸送、Green 関数、Anderson の履歴です。

``nb = 16``\ 、\ ``anderson_depth = 8``\ での見積もりのピーク（GiB）:

.. list-table::
   :header-rows: 1

   * - :math:`N`
     - :math:`B`
     - k 点
     - ``Nmat``
     - ``ND``
     - スロット（パック）
     - ピーク（パック）
     - スロット（密）
     - ピーク（密）
   * - 1
     - 5
     - 32 x 32
     - 1024
     - 20
     - 2.3
     - 10.3
     - 6.2
     - 15.2
   * - 1
     - 9
     - 32 x 32
     - 1024
     - 36
     - 7.6
     - 16.8
     - 20.2
     - 33.9
   * - 2
     - 5
     - 16 x 16
     - 512
     - 80
     - 4.7
     - 12.4
     - 12.5
     - 23.0
   * - 2
     - 5
     - 32 x 32
     - 512
     - 80
     - 18.8
     - 49.4
     - 50.0
     - 91.9
   * - 2
     - 5
     - 32 x 32
     - 1024
     - 80
     - 37.5
     - 98.8
     - 100.0
     - 177.0
   * - 2
     - 9
     - 16 x 16
     - 512
     - 144
     - 15.2
     - 27.1
     - 40.5
     - 65.8
   * - 2
     - 9
     - 32 x 32
     - 512
     - 144
     - 60.8
     - 108.3
     - 162.0
     - 263.3
   * - 2
     - 9
     - 32 x 32
     - 1024
     - 144
     - 121.5
     - 203.9
     - 324.0
     - 481.1

同じ\ :math:`B`\ と\ :math:`N`\ の非スピン軌道のスロットは\ :math:`16`\ 分の1です
（\ ``ND``\ が4倍になるため）。256 GiB のホストでデフォルトの上限（利用可能メモリの
``0.8``\ 倍、最大で約 205 GiB）のとき、パックのレイアウトは\ :math:`N = 2`\ 、
:math:`B = 9`\ 、\ :math:`32 \times 32`\ 、\ ``Nmat = 1024``\ まで（ちょうど上限）、密な
レイアウトは\ :math:`N = 2`\ 、\ :math:`B = 5`\ 、\ :math:`32 \times 32`\ 、\ ``Nmat = 1024``\ を
受け入れます。\ :math:`32 \times 32`\ で\ :math:`B = 9`\ の密な場合は\ ``Nmat <= 256``\
（約 154 GiB）が必要です。多軌道でスピン軌道結合のある密な場合は、ホストだけでは長い
計算になります。\ ``gpu = true``\ では GPU で実行されます（下の\ *デバイスメモリ*\ 、
*A100 での実測速度*\ 、\ :ref:`flex_so_bond_gpu`\ ）。

**上限。** ``longitudinal_bond_memory_cap_gb``\ は\ :ref:`sc_so_bond_memory`\ の
``[eliashberg] bond_memory_cap_gb``\ と同じ意味を持ちます（非スピン軌道 FLEX の
デフォルト 8 GiB はここでは使われません）。

- 未指定: 利用可能なホストメモリの\ ``0.8``\ 倍。\ ``spin-orbital bond memory cap: <c>
  GiB = 0.8 x available <a> GiB (source: <source>)``\ と記録されます（取得元は
  :ref:`sc_so_bond_memory`\ を参照）。どの取得元からも値が得られないときは WARNING
  ``no memory limit could be determined; the admission check is disabled; set
  [mode.param] longitudinal_bond_memory_cap_gb to enable it``\ が出ます。
- 正の値: その GiB 数。
- ``0``\ : 判定なし。WARNING ``[mode.param] longitudinal_bond_memory_cap_gb = 0:
  the memory admission check of the spin-orbital bond path is disabled``\ が出ます。
- 負または有限でない値: 拒否されます（\ ``[mode.param]
  longitudinal_bond_memory_cap_gb must be a finite number >= 0 in spin-orbital
  mode (0 disables the check), got <value>``\ ）。

ジョブの cgroup として見えないバッチシステムのメモリ制限は見積もりから見えません。
バッチシステムでは\ ``longitudinal_bond_memory_cap_gb``\ をジョブのメモリ制限値に
明示的に設定してください。

**振動数バッチ。** ``longitudinal_bond_freq_batch``\ が未指定なら、バッチ\ ``nb``\ は
16、8、4、2、1 のうち（\ ``Nmat``\ を超えない範囲で）見積もりが上限に収まる最大の値で、
``spin-orbital bond FLEX: frequency batch nb = <nb> (the largest of 16, 8, 4, 2,
1 not above Nmat that fits the cap)``\ と記録されます。指定した値（\ ``[1, Nmat]``\ の
整数。それ以外は拒否されます）はそのまま使われ、この行は出ません。

**拒否。** 見積もりが上限を超えると、ボンドの配列を作る前に拒否されます::

   spin-orbital bond FLEX needs an estimated peak of <peak> GiB in phase <phase> (B = <B> channels, ND = B·(2·norb_phys)² = <ND>, nvol = <nvol>, Nmat = <nmat>; one store slot = <slot formula> = <slot> GiB) but the cap is <cap> GiB ([mode.param] longitudinal_bond_memory_cap_gb). <how the batch was chosen> Memory grows as Nmat · nvol · B² · norb_phys⁴. Reduce Nmat or the k grid, or raise [mode.param] longitudinal_bond_memory_cap_gb (0 disables the check); pruning bond shells helps only for shells the per-shell table below shows with negligible coupling.
   rows (phase  name  bytes):
     ...
   shells (shell  |dr|  max|v|):
     ...

``<how the batch was chosen>``\ は次のいずれかです。

- ``The frequency batch was selected automatically; the smallest batch (nb =
  1) was tried.``
- ``longitudinal_bond_freq_batch = <nb> is set; a smaller value, or removing
  it so that the run chooses, lowers the dressing rows.``
- ``longitudinal_bond_freq_batch = 1 is set (the smallest batch).``

``longitudinal_bond_output_full = true``\ では、見積もりに3つのフェーズ
``archive_bubble``\ 、\ ``archive_dressing``\ 、\ ``archive_write``\ （ボンドアーカイブ、
:ref:`flex_so_bond_archive`\ ）が加わります。拒否されたフェーズがそのいずれかのときは、
``<how the batch was chosen>``\ の後に\ ``longitudinal_bond_output_full = true adds the
archive phases (archive_bubble, archive_dressing, archive_write); setting it to
false removes them.``\ という文が続きます。

行の表は見積もりのすべての行を示します。シェルごとの表は、各オフサイトシェルのボンド長と
その行の最大の結合を示し、外側のシェルが結合ゼロだけを持つときは、それらを取り除く
``longitudinal_bond_max_shells``\ の値を示す節で終わります。

**デバイスメモリ**\ （\ ``gpu = true``\ ）。デバイスで計算する計算は、2つの表に照らして
受け入れられます（順序は\ :ref:`flex_so_bond_gpu`\ ）。

- *ホストの表*\ は、上の行からデバイスに置かれる配列を除いたものです。除かれるのは
  バブルの作業領域、ドレッシングのバッチ、W への変換の作業領域（アーカイブのフェーズでも）
  と、ストアをデバイスメモリに置くときのストアのスロットです。加わるのは
  ``pinned_stager``\ （常駐、256 MiB。ホストとデバイスの間のコピーに使うページロックされた
  ステージングバッファ）、\ ``dressing``\ （と\ ``archive_dressing``\ ）の
  ``guard_exact_gather = 16 nb nvol S``\ （ガードがホストでの厳密な分解のために集める
  ブロック。最大で1バッチ）、およびストアをデバイスメモリに置き
  ``longitudinal_bond_output_full = true``\ のときの\ ``archive_transfer``\ と
  ``archive_write``\ の\ ``archive_slot_host = 16 Nmat nvol S``\ （アーカイブのスロットの
  ホスト側のコピー）です。ホストの上限はこの表にだけ適用されます。
- *デバイスの表*\ は下の行からなります。そのピークは最大のフェーズ合計（常駐する行と
  1つのフェーズの和）の\ :math:`1.25`\ 倍で、デバイスメモリの読み取り値の 0.9 倍を
  超えてはなりません。

ここで\ ``S``\ は1つのスロット行列の成分数（密で\ ``ND^2``\ 、パックでその\ :math:`6/16`\ ）、
``P = (2N)^2``\ 、\ ``G = 16 Nmat nvol (2N)^2``\ （Green 関数1つ分の大きさの配列）、
``C = 16 Nmat nvol P^2``\ です。

.. list-table::
   :header-rows: 1
   :widths: 22 36 42

   * - フェーズ
     - 行
     - バイト数
   * - 常駐
     - ``gamma_b``
     - ``16 nvol S``
   * - 常駐
     - ``chibar``\ （ストアをデバイスメモリに置くときのみ）
     - ``16 Nmat nvol S``
   * - 常駐
     - ``fft_plan_cache``\ （フェーズをまたいで保持される cuFFT の作業領域）
     - ``2 C``
   * - 常駐
     - ``flex_arrays``\ 、\ ``green_tails``\ 、\ ``eigenpairs``
     - ``5 G``\ 、\ ``2 G``\ 、\ ``2 x 16 nvol (2N)^2``
   * - 常駐
     - ``device_bookkeeping``\ （パックのレイアウトのインデックス配列）
     - パックで\ ``8 (2 ND + 2 P) + P^2 + 65536``\ 、密で\ ``65536``
   * - ``bubble``
     - ``bubble_pair_block``\ 、\ ``bubble_fft_copy``\ （GPU では最後以外の軸に沿う FFT
       がその入力をコピーするため、バブルの FFT はホストより ``C`` の大きさの配列を
       1 つ多く保持します）
     - ``16 nvol (3 Nmat P^2 + 3 Nmat P + 8 P)``\ 、\ ``C``
   * - ``dressing``
     - ``dress_batch``\ 、\ ``guard_workspace``\ 、\ ``channel0_copy``
     - ``7 x 16 nb nvol S``\ 、\ ``4 x 16 nb nvol S``\ 、\ ``2 x 16 nb nvol P^2``
   * - ``w_conversion``
     - ``w_batch_workspace``\ 、\ ``y_batch``\ 、\ ``w_batch_out``
     - ``4 x 16 nb nvol S``\ 、\ ``16 nb nvol S``\ 、\ ``16 nb nvol S``
   * - ``transport``
     - ``transport``
     - ``4 G + 6 C``
   * - ``green_mu``\ 、\ ``convergence``\ 、\ ``post_scf``
     - ``dyson``
     - ``3 G``
   * - ``dressing``\ 、\ ``w_conversion``\ （ストアをホストメモリに置くときのみ）
     - ``x_batch_staged``
     - ``16 nb nvol S``
   * - ``transport``\ （ストアをホストメモリに置くときのみ）
     - ``transport_pair_staged``
     - ``C``
   * - ``archive_bubble``\ 、\ ``archive_dressing``\
       （\ ``longitudinal_bond_output_full = true``\ のとき）
     - ``bubble``\ の行と、\ ``channel0_copy``\ を除く\ ``dressing``\ の行
       （ストアをホストメモリに置くときは\ ``x_batch_staged``\ を含む）
     - 上と同じ（\ ``archive_transfer``\ にデバイスの行はありません）

2つの表はどちらも INFO レベルで記録されます。ホストの表はすべての計算と同じく、
デバイスの表は\ ``spin-orbital bond FLEX device plan (ESTIMATE): need <need> GiB in
phase <phase> against 0.9 * available <cap> GiB at frequency batch <nb>``\ に続けて
その行として記録されます。

以下のピークは、上のホストの表の場合について\ **計画の行から見積もった値**\ です
（GiB。\ ``nb = 16``\ 、\ ``anderson_depth = 8``\ 、相互作用の型は2つ
（\ ``n_types = 2``\ : ``CoulombIntra``\ と\ ``CoulombInter``\ ）、アーカイブなし）。
ストアの2つの置き場所について示します。ホストの列はデバイスで計算する計算のホストの表で、
ホストの上限と比べられます。これは\ **上限値**\ です。デバイスで計算するとき、ホストの表の
FLEX の行（Green 関数と自己エネルギーの配列、輸送と Dyson のフェーズ）は、その処理が
デバイス上で行われるにもかかわらず CPU での計算と同じ大きさのまま数えられます。

.. list-table::
   :header-rows: 1

   * - :math:`N`
     - :math:`B`
     - k 点
     - ``Nmat``
     - レイアウト
     - デバイスのピーク（ストアはデバイス）
     - ホストのピーク（ストアはデバイス）
     - デバイスのピーク（ストアはホスト）
     - ホストのピーク（ストアはホスト）
   * - 1
     - 5
     - 32 x 32
     - 1024
     - パック
     - 6.3
     - 7.7
     - 3.7
     - 10.6
   * - 1
     - 5
     - 32 x 32
     - 1024
     - 密
     - 11.2
     - 7.7
     - 3.7
     - 15.5
   * - 1
     - 9
     - 32 x 32
     - 1024
     - パック
     - 12.9
     - 7.7
     - 3.7
     - 17.2
   * - 1
     - 9
     - 32 x 32
     - 1024
     - 密
     - 30.9
     - 7.7
     - 6.0
     - 33.0
   * - 2
     - 5
     - 16 x 16
     - 512
     - パック
     - 11.3
     - 6.8
     - 6.1
     - 12.7
   * - 2
     - 5
     - 16 x 16
     - 512
     - 密
     - 22.6
     - 6.8
     - 7.5
     - 22.5
   * - 2
     - 5
     - 32 x 32
     - 512
     - パック
     - 45.2
     - 26.3
     - 24.3
     - 49.7
   * - 2
     - 5
     - 32 x 32
     - 512
     - 密
     - 90.4
     - 26.4
     - 29.8
     - 88.9
   * - 2
     - 5
     - 32 x 32
     - 1024
     - パック
     - 90.4
     - 52.2
     - 48.5
     - 99.1
   * - 2
     - 5
     - 32 x 32
     - 1024
     - 密
     - 168.6
     - 52.3
     - 48.6
     - 177.3
   * - 2
     - 9
     - 16 x 16
     - 512
     - パック
     - 27.1
     - 6.8
     - 8.7
     - 25.8
   * - 2
     - 9
     - 16 x 16
     - 512
     - 密
     - 69.7
     - 6.9
     - 20.6
     - 57.5
   * - 2
     - 9
     - 32 x 32
     - 512
     - パック
     - 108.4
     - 26.4
     - 34.9
     - 102.3
   * - 2
     - 9
     - 32 x 32
     - 512
     - 密
     - 278.8
     - 26.6
     - 82.6
     - 229.1
   * - 2
     - 9
     - 32 x 32
     - 1024
     - パック
     - 195.5
     - 52.3
     - 48.6
     - 204.2
   * - 2
     - 9
     - 32 x 32
     - 1024
     - 密
     - 487.3
     - 52.6
     - 88.7
     - 457.6

ストアをホストメモリに置くと、デバイスはバッチ、バブル、輸送を保持しますがストアは
保持せず、ストアのスロットはホストの表に残ります。

**A100（計画の行から見積もった値）。** 同じ場合について、
``longitudinal_bond_store = "auto"``\ と\ ``"host"``\ のときに受け入れ判定が選ぶもの
です。40 GB のカード（デバイスメモリの読み取り値 39.4 GiB。その 0.9 倍は 35.5 GiB）と
80 GB のカード（79.4 GiB。71.5 GiB）について、上のホストの列を受け入れるホストの
上限を仮定しています。「デバイスのストア」と「ホストのストア」は振動数バッチを示し、
「ホストのみ」は計算がホストで行われることを意味します（\ ``gpu_required = true``\ では
拒否されます）。他のプロセスがデバイスを使っていると読み取り値は小さくなります。

.. list-table::
   :header-rows: 1

   * - :math:`N`
     - :math:`B`
     - k 点
     - ``Nmat``
     - レイアウト
     - 40 GB、\ ``"auto"``
     - 40 GB、\ ``"host"``
     - 80 GB、\ ``"auto"``
     - 80 GB、\ ``"host"``
   * - 1
     - 5
     - 32 x 32
     - 1024
     - パック
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 1
     - 5
     - 32 x 32
     - 1024
     - 密
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 1
     - 9
     - 32 x 32
     - 1024
     - パック
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 1
     - 9
     - 32 x 32
     - 1024
     - 密
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 5
     - 16 x 16
     - 512
     - パック
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 5
     - 16 x 16
     - 512
     - 密
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 5
     - 32 x 32
     - 512
     - パック
     - ホストのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 5
     - 32 x 32
     - 512
     - 密
     - ホストのストア、nb 16
     - ホストのストア、nb 16
     - ホストのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 5
     - 32 x 32
     - 1024
     - パック
     - ホストのみ
     - ホストのみ
     - ホストのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 5
     - 32 x 32
     - 1024
     - 密
     - ホストのみ
     - ホストのみ
     - ホストのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 9
     - 16 x 16
     - 512
     - パック
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 9
     - 16 x 16
     - 512
     - 密
     - ホストのストア、nb 16
     - ホストのストア、nb 16
     - デバイスのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 9
     - 32 x 32
     - 512
     - パック
     - ホストのストア、nb 16
     - ホストのストア、nb 16
     - ホストのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 9
     - 32 x 32
     - 512
     - 密
     - ホストのストア、nb 4
     - ホストのストア、nb 4
     - ホストのストア、nb 8
     - ホストのストア、nb 8
   * - 2
     - 9
     - 32 x 32
     - 1024
     - パック
     - ホストのみ
     - ホストのみ
     - ホストのストア、nb 16
     - ホストのストア、nb 16
   * - 2
     - 9
     - 32 x 32
     - 1024
     - 密
     - ホストのみ
     - ホストのみ
     - ホストのストア、nb 8
     - ホストのストア、nb 8

**A100 での実測。** NVIDIA A100-PCIE-40GB（CuPy 13.6.0、numpy 1.26.4）で、2 軌道の場合
（\ ``norb_phys = 2``\ 、\ :math:`B = 5`\ 、16 x 16、\ ``Nmat = 512``\ 、\ ``nb = 16``\ ）の
SCF 写像 1 回をフェーズごとに追跡しました。表は、各フェーズでの CuPy メモリプールの
最大使用量の\ **実測値**\ を、そのフェーズのデバイスの行（常駐の行とそのフェーズの行。
1.25 の余裕は含めない）と並べ、「実測 / 見積もり」として GiB で示します。追跡は
計算全体の外で写像を 1 回実行するので、保持する FLEX の常駐配列は行が計上する量より
少なくなります。各フェーズだけの増加（そのフェーズが確保する配列）は
そのフェーズの行に収まりました。

.. list-table::
   :header-rows: 1

   * - レイアウト、ストア
     - ``bubble``
     - ``dressing``
     - ``w_conversion``
     - ``transport``
   * - パック、デバイスメモリ
     - 7.51 / 8.01
     - 6.02 / 7.56
     - 5.83 / 6.79
     - 7.64 / 9.04
   * - パック、ホストメモリ
     - 2.82 / 3.32
     - 1.46 / 3.02
     - 1.31 / 2.25
     - 2.95 / 4.85
   * - 密、デバイスメモリ
     - 15.34 / 15.84
     - 15.56 / 18.07
     - 14.78 / 16.09
     - 15.34 / 16.87
   * - 密、ホストメモリ
     - 2.84 / 3.34
     - 3.45 / 5.96
     - 2.67 / 3.98
     - 2.84 / 4.87

cuFFT のプランキャッシュは、行\ ``fft_plan_cache``\ の 1.0 GiB に対して 0.566 GiB を
保持しました。行\ ``bubble_fft_copy``\ はこの測定に基づきます。

**A100 での実測速度。** NVIDIA A100-PCIE-40GB（CuPy 13.6.0、numpy 1.26.4）での SCF 写像
1 回の実時間で、ウォームアップの写像 1 回のあとの 3 回の中央値です
（\ ``benchmarks/bench_so_bond_flex_gpu.py``\ ）。ホストのみの計算は 32 物理コアで 32 スレッド
（OpenBLAS と FFT）を使い、GPU の計算はホストのスレッド 1 つで実行しました。\ *大*\ : 2 軌道
（\ ``norb_phys = 2``\ ）、\ :math:`B = 5`\ 、16 x 16、\ ``Nmat = 512``\ 、\ ``nb = 16``\ 。
*小*\ : 1 軌道、\ :math:`B = 5`\ 、8 x 8、\ ``Nmat = 64``\ 、バッチは受け入れ判定が選んだもの
（パックの場合は S\ :sub:`z` を保存するゼーマンのバンド、密の場合はスピン反転のホッピング）。
これらの数値はこの構成に限ったものです:

.. list-table::
   :header-rows: 1

   * - 場合
     - ホストのみ (s)
     - ストアはホストメモリ、計算はデバイス (s)
     - ストアはデバイスメモリ (s)
   * - パック、小
     - 0.429
     - 0.214 (2.0x)
     - 0.185 (2.3x)
   * - 密、小
     - 0.677
     - 0.116 (5.8x)
     - 0.076 (8.9x)
   * - パック、大
     - 282.442
     - 16.574 (17.0x)
     - 2.157 (131x)
   * - 密、大
     - 666.601
     - 6.680 (99.8x)
     - 2.934 (227x)

括弧内はホストのみの計算に対する速度比です。大きい場合のフェーズ（写像 1 回あたりの
秒の中央値）:

.. list-table::
   :header-rows: 1

   * - 場合、モード
     - ``bubble``
     - ``dressing``
     - ``w_conversion``
     - ``transport``
   * - パック、ホストのみ
     - 145.8
     - 86.2
     - 11.8
     - 37.4
   * - パック、ストアはホストメモリ
     - 5.19
     - 1.49
     - 0.57
     - 8.33
   * - パック、ストアはデバイスメモリ
     - 0.25
     - 1.07
     - 0.21
     - 0.34
   * - 密、ホストのみ
     - 140.4
     - 316.4
     - 27.7
     - 180.8
   * - 密、ストアはホストメモリ
     - 1.40
     - 2.66
     - 1.12
     - 1.21
   * - 密、ストアはデバイスメモリ
     - 0.21
     - 1.84
     - 0.26
     - 0.32

ストアをホストメモリに置くとき、パックのレイアウトはストアが小さいにもかかわらず
バブルと輸送で密より遅くなります。チャネル対ごとにセクターの断片をインデックス配列で
ホスト上に散らし（バブル）または集める（輸送）のに対し、密のストアは対ブロックの
ストライド付きビューをそのままコピーするためです。測定したすべての場合で、ストアを
ホストメモリに置いてデバイスで計算する方がホストで計算するより速かったため、
``"auto"``\ はストアがデバイスメモリに収まらないときこれを採ります
（\ :ref:`flex_so_bond_gpu`\ ）。

.. _flex_so_bond_gpu:

GPU での実行
""""""""""""

.. important::

   **動作の変更。** ``gpu = true``\ でスピン軌道ボンド FLEX が GPU 上で実行されるように
   なりました。以前の版はこれを警告付きで無視し、ホストで実行していました。以前の版が
   拒否していた\ ``gpu_required = true``\ と\ ``longitudinal_bond_store = "device"``\ も
   受け付けるようになりました。そのような入力を CPU で実行し続けるには
   ``gpu = false``\ にしてください。\ ``gpu = true``\ ではメモリの受け入れ判定は
   バックエンドが決まってから、つまり H0 の対角化と化学ポテンシャルの初期探索のあとに
   行われます。そのため、使える GPU のないホストでは、ホストの上限を超える入力は
   ``gpu = false``\ のときのような事前チェックではなく、その時点で拒否されます。

``gpu = true``\ で CuPy と CUDA デバイスが使えるとき、SCF の各写像はデバイス上で
実行されます。Green 関数（\ :math:`S_z`\ が保存されるときはセクターごと）、密度、
ボンドのバブル、条件数ガード付きのドレッシング、W への変換、自己エネルギーの輸送、
新しい自己エネルギーの Green 関数です。ホストに残るのは、H0 の固有値分解と化学
ポテンシャルの探索（すべての FLEX の GPU 計算と同じ）、自己エネルギーの混合、静的な
RPA 極の指標（\ :math:`\nu = 0`\ のスライスをホストにコピーします）、ガードの厳密な
分解、出力ファイルです。chi0q と chiq のチャネル 0 ブロックは写像ごとにホストに
コピーされます。演算は CPU での計算と同じです。テストスイートは、numpy で計算する CuPy の
代用品の上でデバイスのコードを実行し、写像、アーカイブのパス、計算全体が CPU での計算を
各配列の大きさに対して相対\ :math:`10^{-14}`\ で再現することを確かめます（多くの配列は
ビット単位で一致）。実際の GPU ではライブラリの丸めが異なります。GPU のテストは、写像を
相対\ :math:`10^{-12}`\ 以内（条件数\ :math:`\kappa`\ が\ :math:`10^2`\ 以下のドレッシング
について）、計算の chi0q、chiq、自己エネルギーを\ :math:`10^{-10}\kappa`\ 以内で
受け入れます。

**A100 での実測。** NVIDIA A100-PCIE-40GB（CuPy 13.6.0、numpy 1.26.4）では、同じ入力での
デバイスの写像とホストの写像の差は、相対値の最大でおよそ\ :math:`5 \times 10^{-16}`
（\ :math:`\kappa \approx 1.6`\ --1.7）でした。密とパックの両方のレイアウト、ストアを
デバイスメモリとホストメモリに置く両方の場合です。化学ポテンシャルを固定した計算全体も、
最初の写像のあとでおよそ\ :math:`5 \times 10^{-16}`\ まで一致し、ホストと同じ反復回数で
収束しました（パックのテストケースで 23 回、密で 22 回）。

**受け入れ判定。** 2段階で行います。

1. H0 を対角化する前の事前チェックは受け入れ判定を準備し（ボンドのトポロジー、
   レイアウトとその理由の行、ホストの上限、アーカイブのレイアウト）、
   ``spin-orbital bond FLEX: gpu = true is set; the memory admission runs once the
   backend is known``\ と記録します。ここではメモリを理由に拒否することはありません。
2. バックエンドが決まった後、計算の配列をデバイスに移す前に、計算で1回だけの
   受け入れ判定を行います。CuPy のメモリプールの空きブロックを解放し、デバイスメモリを
   1回読み取り、ストアの置き場所と振動数バッチを選びます。候補は、ホストの表がホストの
   上限に収まり、デバイスのピークが読み取り値の 0.9 倍に収まる最大のバッチ（\ ``Nmat``\ を
   超えない 16、8、4、2、1、または指定した\ ``longitudinal_bond_freq_batch``\ ）で
   採られます（\ :ref:`flex_so_bond_memory`\ の「デバイスメモリ」）。ホストの上限が
   制限するのはホストに置かれる量だけで、デバイスに置かれる配列はそこに数えません。

候補は次の順に試されます。

- **デバイスメモリ**\ のストア。\ ``longitudinal_bond_store = "auto"``\ （デフォルト）
  または\ ``"device"``\ のとき。\ ``"auto"``\ がこれを採るのは、そのバッチが
  ``min(nb_host, ceil(4096 / nvol))``\ 以上のときだけです。\ ``nb_host``\ はホストの上限が
  受け入れる最大のバッチです（それより小さいバッチではデバイスを使い切れません）。
- **ホストメモリ**\ のストアとデバイスでの計算。\ ``longitudinal_bond_store = "host"``\ の
  とき、および\ ``"auto"``\ でストアがデバイスメモリに収まらない（または上のバッチより
  小さくしか収まらない）とき。各写像はストアのバッチをホストとデバイスの間でコピー
  しますが、A100-PCIE-40GB で測定したすべての場合で、それでもホストでの計算より 2 から
  100 倍速くなりました（\ :ref:`flex_so_bond_memory`\ の\ *A100 での実測速度*\ ）。
- それ以外（\ ``"auto"``\ または\ ``"host"``\ で、バッチと輸送もデバイスが保持できない
  とき）は、計算は\ **ホストで**\ （numpy で）、
  CPU での計算の受け入れ判定で行われ、次の WARNING が出ます::

     longitudinal_bond_store = '<request>': the spin-orbital bond store does not fit on the device (<reason>); this run computes on the host (numpy); frequency batch <nb>.
     longitudinal_bond_store = 'host': the spin-orbital bond FLEX does not fit on the device (<reason>); this run computes on the host (numpy); frequency batch <nb>.

  （2行目は、ストアがすでにホストメモリにある\ ``"host"``\ のとき）。
  ``<reason>``\ は、採れなかった各候補のデバイスの必要量、フェーズ、読み取り値の 0.9 倍を
  示します。\ ``gpu_required = true``\ ではこの計算は代わりに拒否されます（下記）。

決定は INFO レベルで、次のいずれかとして記録されます::

   longitudinal_bond_store = '<request>': the spin-orbital bond store is kept in DEVICE memory (<size> GiB, layout <layout>); frequency batch <nb>.
   longitudinal_bond_store = '<request>': the spin-orbital bond store is kept in HOST memory (<size> GiB, layout <layout>): <reason>; the bubble, the dressing and the transport run on the device; frequency batch <nb>.

デバイスメモリを読み取れないときは、ストアはホストメモリに置かれ、デバイスの行は
検査されません（WARNING ``the GPU backend is active but the device memory could not be
queried; the spin-orbital bond store stays in host memory and the device rows are not
checked (frequency batch <nb>).``\ ）。このとき\ ``"device"``\ は拒否されます。ストアを
開くと、計算はその設定を INFO レベルで記録します::

   spin-orbital bond FLEX on the device: guard_method <method>, guard_exact <mode>, frequency batch <nb>, bond store in <device|host> memory

**転送量。** 受け入れ判定は、ホストとデバイスの間の転送量の見積もりを、SCF の写像
1回あたりと、ボンドアーカイブを書き出すときはアーカイブの1回分について記録します。
数えるのは2次元以上の配列（ブロック、バッチ、Green 関数の大きさの配列）で、スカラーや
小さなインデックスのベクトルは含めません::

   spin-orbital bond FLEX host <-> device transfer (ESTIMATE): per SCF map <h2d> GiB host-to-device, <d2h> GiB device-to-host; the bond archive once: <ah2d> GiB host-to-device, <ad2h> GiB device-to-host

セミコロンより後の部分はアーカイブがあるときだけ出ます。ストアをデバイスメモリに
置くと、ホストからデバイスへの部分の見積もりは 0 です。ボンドの経路はその向きには何も
コピーしません（パックのレイアウトでは\ ``P x P``\ のインデックスのマスクを1回だけ）。
デバイスからホストへの転送は、チャネル 0 ブロック、極の指標の静的スライス、厳密なガードの
ブロック（最大ですべてのブロック）、Green 関数の大きさの配列5つです。ストアをホストメモリに
置くと、写像ごとにスロット4つ分（各方向に2つ分）が加わります。見積もりには、ホストで混合した
自己エネルギーを計算がデバイスへ直接コピーする分（写像ごとに Green 関数の大きさの配列
1つ）は含まれません。ベンチマークの転送の計数にも含まれません。

**gpu_required。** ``gpu = true``\ のとき、\ ``gpu_required = true``\ は、計算がホストで行われる
ことになるすべての場合を拒否します（\ ``gpu = false``\ では効果を持ちません）。使える CuPy / CUDA デバイスがないときは、バックエンドを決める時点で
計算が止まります（\ ``gpu_required``\ を指定したすべての FLEX 計算と同じ）。ボンド FLEX が
デバイスに収まらないとき::

   gpu_required = true: the spin-orbital bond FLEX does not fit the device (longitudinal_bond_store = '<request>': <reason>): device need <need> GiB at frequency batch <nb> against 0.9 * available <cap> GiB, so it would compute on the host. Reduce longitudinal_bond_freq_batch, Nmat or the k grid, or set gpu_required = false to allow the host run.

対処は、小さいバッチ、\ ``Nmat``\ 、k 点でデバイスの行を減らすこと、\ ``gpu_required = false``\ で
ホストでの計算を許すことです。ストアをホストメモリに置いて計算をデバイスで行うことは、
``"auto"``\ と\ ``"host"``\ がすでに試しているので勧められません。デバイスでの配置のホストの
行がすべてのバッチでホストの上限を超えるときは、拒否は代わりに上限を示します::

   gpu_required = true: the host rows of the spin-orbital bond FLEX with the computation on the device exceed the host cap (longitudinal_bond_store = '<request>': <reason>), so it would compute on the host. Raise [mode.param] longitudinal_bond_memory_cap_gb, or reduce the k grid or Nmat.

**longitudinal_bond_store = "device"**\ には\ ``gpu = true``\ が必要です（ない場合は入力を
読む時点で拒否されます: ``[mode.param] longitudinal_bond_store = "device" needs gpu =
true (the bond block store can only be kept in device memory on the GPU backend); use
"auto" or "host".``\ ）。GPU バックエンドが numpy にフォールバックしたとき:
``[mode.param] longitudinal_bond_store = "device" needs the GPU backend (gpu = true with
a usable CuPy / CUDA device); this run uses numpy. Use "auto" or "host".``\ 。最小の
バッチでもストアが収まらないとき::

   spin-orbital bond FLEX needs an estimated device peak of <peak> GiB in phase <phase> (B = <B> channels, ND = B·(2·norb_phys)² = <ND>, nvol = <nvol>, Nmat = <nmat>, frequency batch <nb>, bond store in device memory) but 0.9 × the available device memory is <cap> GiB. longitudinal_bond_store = "device" is set. Reduce Nmat or the k grid, set [mode.param] longitudinal_bond_store = "host" when the store is the excess, or run with gpu = false.
   rows (phase  name  bytes):
     ...

その計画のホストの表がホストの上限を超えるときは、代わりに「メモリ」のホストの上限
超過のメッセージが出ます（ストアはホストの行ではないので、最大のホストの行を示します）。

**メモリ不足。** 受け入れ判定はデバイスを1回だけ読み取るので、他のプロセスや断片化に
よってストアの確保が失敗することがあります。これは最初の SCF 写像の前（H0 の対角化と化学
ポテンシャルの初期探索のあと）に起こります。

- ``"auto"``\ では、確保しかけたストアを解放し、メモリプールの空きブロックをドライバに
  返し、ホストメモリのストア（計算はデバイスのまま）を同じ読み取り値に対して、バッチを
  探し直して受け入れ直します。この時点で計算はすでにデバイス上にあるので、この
  受け入れ直しはホストでの計算に切り替えません。ホストメモリのストアが収まらないときは、
  計画のメッセージで拒否されます。計画がまだ必要とする量の空きがいまのデバイスにも
  なければ\ ``longitudinal_bond_store = "auto": allocating the spin-orbital bond store on
  the device failed (<error>) and the host store does not fit the device either
  (need <need> GiB still to allocate on the device, the resident rows not allocated
  yet and the largest phase with the 1.25 margin, against 0.9 * available <cap> GiB
  now); reduce longitudinal_bond_freq_batch, Nmat or the k grid, or run with gpu =
  false.``\ で拒否されます（その時点でデバイスを読み取れない
  ときは、この検査は WARNING 付きで省かれます）。成功すれば、計算は WARNING
  ``longitudinal_bond_store = "auto": allocating the spin-orbital bond store on the
  device failed (<error>); it is kept in HOST memory instead. No SCF map has run yet,
  so the run is otherwise unchanged.``\ を出して続きます。
- ``"device"``\ では、エラーを助言\ ``use longitudinal_bond_store = "auto" (the host store
  when the device store cannot be allocated) or "host".``\ とともに記録して計算は止まります。

反復中のメモリ不足は再試行しません。

**デバイス上のガード。** ドレッシングの条件数ガード（\ ``longitudinal_bond_cond_tol``\ ）は、
すべてのブロックの条件スコアをデバイス上で上下から抑え（パックのレイアウトでは
:math:`S_z`\ セクターごと。ブロックの最小・最大の特異値はそのセクターでの最小・最大
です）、バッチの最小値になり得るブロックだけをホストで厳密に分解します。
``longitudinal_bond_guard_exact``\ は、非スピン軌道の GPU 経路と同じ規則で、それを行う
タイミングを選びます。

- ``"decide"``\ （デフォルト）: すべてのブロックの合格がバウンドだけで証明できる振動数
  バッチは、厳密な分解なしで合格とします。それ以外は\ ``"always"``\ と同じく分解します。
  最後の写像になり得る写像（\ ``IterationMax``\ 回目の写像と、収束判定を満たし得る
  写像）は\ ``"always"``\ と同じく分解します。写像の最小値を厳密に計算していないとき、
  ``guards:``\ 行には値の代わりに\ ``bond cond_min spinful in bracket [<low>, <up>]
  (interval bound, no exact SVD; smallest upper end at <where>)``\ が出ます。
  厳密な最小値は\ ``[<low>, <up>]``\ の範囲にあり、\ ``<where>``\ は\ ``flat index <i>``\ で、
  ``<i> = l * nvol + q``\ は上限が最小となる（ボソン格子インデックス, :math:`q`\ 点）を平坦化
  した位置です。位置が記録されていないときは\ ``<where>``\ は\ ``n/a``\ です。このときパックのレイアウトでは最小・最大の特異値の
  セクターは\ ``None``\ になります。
- ``"always"``\ : すべての写像で、選んだブロックを厳密に分解します。

ガードの拒否とそのメッセージはモードによりません。ボンドアーカイブの最後の感受率の
パスは常に\ ``"always"``\ と同じく実行されます。ホストで計算する計算は、設定によらず
すべてのブロックを厳密に分解します（\ ``gpu = true``\ のときは、計算の開始時にこのキーの
INFO を記録します）。

**CPU へのフォールバック。** CuPy や CUDA デバイスがないとき、\ ``gpu = true``\ は
すべての FLEX 計算と同じ警告を出して numpy にフォールバックし、受け入れ判定は
バックエンドが決まった時点で CPU での計算のもの（同じバッチ、同じメッセージ）になります。
ボンド FLEX がデバイスに収まらないときも、受け入れ判定はホストを選びます（上記）。
いずれの場合も計算全体が CPU で行われ、結果は\ ``gpu = false``\ の計算と同じで、
ファイルに実行メンバーは書かれません。

**ボンドアーカイブ。** ``longitudinal_bond_output_full = true``\ では、最後の感受率の
パスもデバイス上で実行されます。そのスロットはホストにコピーされ（フェーズ
``archive_transfer``\ ）、検査（complex128、C 連続）を経てからアーカイブが書き出されます。
アーカイブは\ :ref:`flex_so_bond_archive`\ のもので、下の実行メンバーを持ちます。

**実行メンバー。** デバイスで計算した計算は、その設定を\ ``green.npz``\ 、\ ``sigma.npz``\ 、
``chi0q.npz``\ 、\ ``chiq.npz``\ とボンドアーカイブに、0 次元のメンバーとして記録します。

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - メンバー
     - 内容
   * - ``longitudinal_bond_device``
     - ``"cupy"``
   * - ``longitudinal_bond_guard_method``
     - デバイス上のドレッシングのガードの方法（\ ``"interval"``\ ）
   * - ``longitudinal_bond_guard_exact``
     - 設定値。\ ``"decide"``\ または\ ``"always"``
   * - ``longitudinal_bond_nb``
     - 振動数バッチ（整数）
   * - ``longitudinal_bond_store_resident``
     - ``"device"``\ または\ ``"host"``\ 。ボンドのストアを置いた場所

これらは\ **条件付き**\ です。デバイスで計算した計算だけが書き出します。これらが
ないことはホストで計算したことを意味しますが、それはこの版以降に書き出したファイル
についてだけです。以前の版のファイルはこれらを持ちません。スピン軌道の読み込み側
（\ ``[eliashberg] bond_green``\ の\ ``hwave_sc``\ 、\ ``load_so_bond_archive``\ ）は、
これらがあってもなくてもファイルを受け付けます。

反復のログ
""""""""""

:math:`\nu = 0`\ でのスピンフルなボンドチャネルの RPA 極の指標
（ラベル\ ``RPA pole indicator max_q eig[-chibar_B Gamma_B] (spinful) (q, i nu =
0)``\ ）は、最初と最後の写像、および反復が初めて発散的に見えた写像では INFO レベルで、
それ以外では DEBUG レベルで記録されます。各写像は INFO レベルで、ドレッシングの最小の
条件スコア（\ ``bond cond_min spinful``\ 。パックのレイアウトでは最小・最大の特異値の
:math:`S_z`\ セクターも。デバイス上で厳密に計算しなかった最小値は区間で示されます。
:ref:`flex_so_bond_gpu`\ を参照）を記録します。最後の
写像の後に極をもう一度検査し、指標が 1 以上なら\ ``The final FLEX state (its
effective interaction W and self-energy) is built on that susceptibility; it
describes no physical state and is still reported.``\ で終わる WARNING が出ます
（\ :ref:`bond_rpa_pole`\ を参照）。各計算は\ ``bond store: W is written over chibar
in place (no later reader of chibar; chibar_w archive: none)``\ も記録します。

出力
""""

- ``green.npz``\ と\ ``sigma.npz``\ はオンサイトのスピン軌道 FLEX と同じもの
  （\ :ref:`flex_so_output_files`\ を参照）で、最終状態のものです。
- ``chi0q.npz``\ と\ ``chiq.npz``\ は、\ **最後の写像**\ の\ :math:`\bar\chi_B`\ と
  :math:`\chi_B`\ のチャネル 0 ブロックです。これはオンサイトの対（\ :math:`n_d = 2N`\ ）
  の感受率で、\ :math:`\chi_B`\ のチャネル 0 ブロックはすでに\ :math:`B`\ 個すべての
  ボンドチャネルでドレスされています。オンサイトのスピン軌道の出力と同じ形状と
  規約（\ ``(nmat, nvol, nd, nd, nd, nd)``\ 、\ ``chi_convention = "spin_orbital"``\ ）で
  持ちます。\ :math:`B = 1`\ ではオンサイトの配列に一致します。これらは
  ``[file.output]``\ で指定したときだけ書き出され、\ ``IterationMax = 0``\ （写像を1回も
  行わない）では書き出されません。\ ``longitudinal_bond_*``\ のメンバーは、デバイスで
  計算した計算の実行メンバー（下記）を除き、これらには書き込まれません。chi0q か chiq を書き出すとき、計算は INFO レベルでそのことを
  記録します。ボンドアーカイブなしでは::

     spin-orbital bond FLEX: chi0q and chiq are the channel-0 blocks of chibar_B and chi_B of the last SCF iteration; the bond-resolved arrays are written only with longitudinal_bond_output_full = true.

  ボンドアーカイブありでは（\ :ref:`flex_so_bond_archive`\ ）::

     spin-orbital bond FLEX: chi0q and chiq are the channel-0 blocks of chibar_B and chi_B of the last SCF iteration; the bond archive holds chi_B of the final Green function.

- ``block_layout``\ : green、sigma、chi0q、chiq は計算のレイアウト（\ ``"dense"``\ または
  ``"sz_packed"``\ 、0 次元の文字列）を記録します。\ ``IterationMax = 0``\ では green と
  sigma が記録します（このとき chi0q と chiq は書き出されません）。どれも
  ``sz_sector_*``\ のメンバーは持ちません。この版より前に書き出されたこの経路の出力には
  ``block_layout``\ がなく、スピン軌道の読み込み側は不正なファイル
  （\ ``member block_layout is missing``\ ）として拒否します。この版で作り直してください。

- 来歴: すべてのファイルは\ ``producer_stage = "flex_so_bond"``\ 、
  ``fp_capability = "so_bond"``\ 、解決したボンドトポロジーのダイジェスト
  （\ ``fp_resolved_topology``\ ）を持ちます。\ ``payload_kind``\ は chi0q/chiq では
  ``"last_map"``\ 、green/sigma では\ ``"final_state"``\ で、各ファイルの\ ``fp_green``\ は
  そのファイルを作った Green 関数のダイジェストです。chi0q/chiq では最後の写像の Green
  関数、green/sigma では最終（混合後）の Green 関数です。一般に両者は異なります。
  ``state_*``\ のメンバーも同じ規則に従い、chi0q/chiq は最後の写像の状態点（その
  ``mu``\ と密度）を、green/sigma は最終状態の状態点を記録します。

- 実行メンバー（条件付き）: デバイスで計算した計算は、green、sigma、chi0q、chiq に
  ``longitudinal_bond_device``\ 、\ ``longitudinal_bond_guard_method``\ 、
  ``longitudinal_bond_guard_exact``\ 、\ ``longitudinal_bond_nb``\ 、
  ``longitudinal_bond_store_resident``\ を書き込みます（\ :ref:`flex_so_bond_gpu`\ の
  「実行メンバー」を参照）。ホストでの計算は書き込みません。これらがないことがホストでの
  計算を意味するのは、この版以降に書き出したファイルについてだけです。

.. important::

   ``hwave_sc``\ はこの経路の\ ``green.npz``\ を\ ``[eliashberg] bond_green``\ で読みます
   （\ :ref:`sc_so_bond_green`\ ）。ボンドアーカイブは、動的なボンド経路が
   ``chi0q_mode = "flex"``\ で読みます（\ :ref:`sc_so_bond_dynamic`\ ）。
   ``[eliashberg] bond_channels = true``\ を指定しない\ ``chi0q_mode = "flex"``\ のスピン軌道\ ``hwave_sc``\ （静的・動的）は、
   この経路の chi0q、chiq、green、sigma を、すべての\ :math:`B`\ で、ファイル名を
   示して拒否します::

      [mode] enable_spin_orbital = true (hwave_sc, issue #83): '<file>' was written by the spin-orbital FLEX with bond channels ([mode.param] longitudinal_bond_channels = true): the chi0q, chiq and green of that run describe the bond-resolved run, which [eliashberg] chi0q_mode = "flex" cannot use. Re-run FLEX with longitudinal_bond_channels = false for this mode.

   ``chi0q_mode = "load"``\ も、この経路の\ ``chi0q.npz``\ を、ヘッダー
   （メンバー名と 0 次元のマーカー。\ ``block_layout``\ または\ ``producer_stage = "flex_so_bond"``\ ）だけで、配列を
   読む前に拒否します。メッセージは読み込み経路を名指しします::

      [mode] enable_spin_orbital = true with [eliashberg] chi0q_mode = "load": '<file>' was written by the spin-orbital FLEX with bond channels ([mode.param] longitudinal_bond_channels = true); its chi0q describes the bond-resolved run and cannot be loaded as an on-site chi0q. Load the chi0q.npz of a spin-orbital RPA run or of a spin-orbital FLEX run with longitudinal_bond_channels = false. For the bond model set [eliashberg] bond_channels = true with bond_green.

   オフサイトのある模型のペアリングには、\ ``hwave_sc``\ のボンド経路を使ってください。
   動的な経路（\ :ref:`sc_so_bond_dynamic`\ ）は、この FLEX のボンド感受率を、
   すべてのボソン振動数について下記のボンドアーカイブから読みます。動的な経路と
   静的な経路（\ :ref:`sc_so_bond_static`\ ）はどちらも、ボンドのバブルを裸のバンド
   （Transfer と Extern）から、または\ ``[eliashberg] bond_green``\ を指定すれば
   この FLEX の\ ``green.npz``\ から作ることもできます（\ :ref:`sc_so_bond_green`\ ）。
   この FLEX はフィリング指定（\ ``filling``\ を指定し、\ ``mu``\ は指定しない）で、
   ``[file.output] green``\ を指定し、\ ``hwave_sc``\ の計算と同じ\ ``T``\ 、
   ``filling``\ 、\ ``Nmat``\ で実行してください。

この版で使えないもの: プロセス内のペアリング、半分のボソン
格子、初期値（\ ``sigma_init``\ 、\ ``trans_mod``\ 、\ ``green_init``\ 。オンサイトの
スピン軌道 FLEX と同じ）。この経路には一様松原格子が必要で、\ ``flex_hartree_fock``\ のその他の条件（副格子なし、
偶数の\ ``Nmat``\ ）も適用されます。Extern 場は受け付けます
（\ :ref:`flex_spin_orbital`\ を参照）。\ ``hwave_tsweep``\ はこの経路を、FLEX のみの掃引
（\ ``[continuation] run_eliashberg = false``\ ）で\ ``warm_start = false``\ のときだけ
実行します。各段は裸の Hartree-Fock 状態から始まります。\ ``warm_start = true``\ は、
すべてのスピン軌道計算と同じく拒否されます。ボンドチャネルを使う計算では
``run_eliashberg = true``\ も拒否されます。

.. _flex_so_bond_archive:

ボンドアーカイブ
""""""""""""""""

``longitudinal_bond_output_full = true``\ のとき、計算はスピン軌道ボンドアーカイブ
（\ ``bond_archive_schema = 4``\ ）を書き出します。中身は\ **最終**\ の Green 関数の
ボンド分解したドレスド感受率\ :math:`\chi_B`\ 、裸のボンドバーテックス\ :math:`\Gamma_B`\ 、
およびその両方の来歴で、それを作った Green 関数の隣に置かれます。\ ``hwave_sc``\ は、
動的なボンド経路の\ ``chi0q_mode = "flex"``\ で、このアーカイブと対となる
``green.npz``\ を読みます（\ :ref:`sc_so_bond_dynamic`\ ）。静的なボンド経路が読むのは
対となる\ ``green.npz``\ だけで、\ ``[eliashberg] bond_green``\ で指定します
（\ :ref:`sc_so_bond_green`\ ）。Python のコードからは関数\ ``load_so_bond_archive``\ で
読み（下の「読み込み」）、スクリプトでは\ ``numpy.load``\ でメンバーを見ます（下の
「手で中身を見る」）。

**設定。** :ref:`flex_so_bond_tutorial`\ の入力（上の「入力」）に加えて、アーカイブには
フラグと green の出力の2つの設定が必要です。

.. code-block:: toml

   [mode.param]
     longitudinal_bond_output_full = true
     # longitudinal_bond_output_layout = "sidecar"   # 任意。下を参照
   [file.output]
     path_to_output = "output"
     green = "green"                          # 必須: 対となる green ファイル
     longitudinal_bond = "longitudinal_bond"  # デフォルトの名前

以下では、\ ``green.npz``\ は設定した\ ``[file.output] green``\ のファイルを、
``longitudinal_bond.npz``\ は設定したアーカイブを表します。メッセージ中の\ ``<head>``\ は
``[mode] enable_spin_orbital = true with [mode.param] longitudinal_bond_channels = true (FLEX)``\ を
表します。

- アーカイブは\ ``[file.output] longitudinal_bond``\ （デフォルト
  ``longitudinal_bond.npz``\ 。\ ``.npz``\ のない名前には、他のアーカイブと同じく
  接尾辞が付きます）に書き出されます。\ ``longitudinal_bond_output_full = true``\ が
  なければこのキーは無視され、INFO が1行出ます: ``[file.output] longitudinal_bond
  is written only with [mode.param] longitudinal_bond_output_full = true; no bond
  archive is written by this run.``
- ``[file.output] green``\ が必要です。アーカイブは green ファイルを対となるファイル
  （companion）として記録します。\ ``[file.output]``\ のキーは大文字小文字を区別します
  （\ ``Green``\ というキーでは green は出力されません）。このキーがないと計算の前に
  拒否されます: ``<head>: longitudinal_bond_output_full = true needs [file.output]
  green (the bond archive names the Green function its susceptibility was built
  from as its companion green_file; [file.output] keys are case-sensitive); add
  green to [file.output].``
- green ファイルはアーカイブと同じディレクトリかその下に置く必要があります:
  ``<head>: the bond archive '<archive>' and its companion green file '<green>'
  must be in the same directory or the green file below it (green_file is stored
  as a relative path without '..').``
- ``longitudinal_bond_output_layout``\ （大文字小文字を区別しません）:

  - 未指定: 単一ファイルの\ ``"npz"``\ 。ただし最大の\ ``chi_w``\ メンバーが小配列の上限
    :math:`\min(1\,\mathrm{GiB}, \mathrm{cap}/8)`\ を超えるときはサイドカーのレイアウトが
    選ばれ、INFO ``spin-orbital bond archive: sidecar layout (the member <member> of
    <size> is above the small-array bound <bound>); the susceptibility is written as
    .npy files next to the index.``\ が出ます。cap は計算前のメモリ検査で決まったホストの
    メモリ上限です（\ ``longitudinal_bond_memory_cap_gb``\ 。未指定なら利用可能な
    ホストメモリの 0.8 倍。\ ``0``\ のとき、またはメモリの上限が決められないときは
    上限なしで、小配列の上限は 1 GiB）。ボンドチャネルが複数あると、ピークメモリは
    最大のメンバーの数倍にすぎないので、控えめな cap でも cap / 8 を超えるメンバーは
    サイドカーとして書き出されます。\ ``longitudinal_bond_memory_cap_gb``\ が未指定だと、
    この選択はホストで利用可能なメモリによるので、同じ入力でも計算機によってレイアウトが
    変わり得ます。ホストによらないファイルにするには\ ``longitudinal_bond_output_layout``\ を
    明示してください。
  - ``"sidecar"``\ : 常にサイドカーのレイアウト。
  - ``"npz"``\ : 常に単一ファイル。上限を超えるメンバーは計算の前に拒否されます:
    ``<head>: longitudinal_bond_output_layout = "npz" cannot hold the bond archive
    member <member> (<size>, above the small-array bound <bound> = min(1 GiB, cap
    / 8)); set longitudinal_bond_output_layout = "sidecar" or remove it (the
    sidecar layout is then chosen).``

  ``longitudinal_bond_output_full = true``\ なしの\ ``"sidecar"``\ は、非スピン軌道の
  ボンド FLEX と同じ WARNING 付きで無視されます。
- ``IterationMax = 0``\ では SCF 反復を1回も行わず、アーカイブは書き出されません:
  ``spin-orbital bond archive: IterationMax = 0 runs no map, so no bond archive is
  written.``\ （初期状態の\ ``green``\ と\ ``sigma``\ は\ ``block_layout``\ 付きで
  書き出されます。）

**どの Green 関数か。** ``chi_w``\ は最終の Green 関数、つまり\ ``green.npz``\ の Green
関数の\ :math:`\chi_B`\ です。自己無撞着計算の後の追加の感受率パス1回で求めます。
最終の Green 関数のボンドバブル\ :math:`\bar\chi_B`\ と、その\ :math:`\Gamma_B`\ による
ドレッシングを、すべてのボソン振動数で計算します。有効相互作用も自己エネルギーも
作りません。計算は\ ``spin-orbital bond archive: chi_w is chi_B of the final Green
function (one extra susceptibility pass after the self-consistency).``\ を記録します。
``chi0q.npz``\ と\ ``chiq.npz``\ は\ **最後の SCF 反復**\ のチャネル 0 ブロック
（上の「出力」）なので、\ ``chi_w``\ のチャネル 0 ブロックは一般に\ ``chiq``\ と異なります。
アーカイブの\ ``fp_green``\ は\ ``green.npz``\ の\ ``fp_green``\ に等しくなります。

*コスト。* このパスのコストは、有効相互作用と自己エネルギーを除いた SCF 反復1回分程度です。
デバイスで計算する計算では、このパスもデバイス上で実行され、そのスロットは書き出しの前に
1回だけホストにコピーされます（フェーズ\ ``archive_transfer``\ 。\ :ref:`flex_so_bond_gpu`\ を
参照）。
計算前のメモリ検査（上の\ :ref:`メモリ <flex_so_bond_memory>`\ ）にはこのパスの3つの
フェーズ（\ ``archive_bubble``\ 、\ ``archive_dressing``\ 、\ ``archive_write``\ ）が
加わります。
これらのフェーズは最終状態の配列とパス自身の行を合わせて保持します。

*極の検査。* パスは最終の\ :math:`\bar\chi_B`\ の\ :math:`\nu = 0`\ の断面で RPA 極の
指標を計算し、INFO レベルで記録します。極以上では WARNING（場所
``FLEX longitudinal_bond_channels (spin-orbital, bond archive of the final Green
function)``\ ）が出て、\ ``The bond archive's chi_w is built on that susceptibility; it
describes no physical state and is still written.``\ で終わります
（\ :ref:`bond_rpa_pole`\ を参照）。計算は止まらず、アーカイブは極のメンバー
``rpa_past_pole``\ （\ ``True``\ ）、\ ``rpa_pole_indicator_spinful``\ （浮動小数点数）、
``rpa_pole_q_spinful``\ （\ ``(3,)``\ の浮動小数点数）を持ちます。極より下ではこれらは
ありません。この経路の chi0q と chiq は極のメンバーを持ちません。

*パスでの拒否。* パスのドレッシングは、各 SCF 反復と同じく\ ``longitudinal_bond_cond_tol``\ で
検査されます。パスの後、計算はドレッシングのボンドの最小の条件スコア（\ ``cond_min``\ ）を
INFO レベルで記録します: ``spin-orbital bond archive: guards of the final
susceptibility pass: bond cond_min spinful <cond> (tol <tol>)``\ 。ガードが拒否すると
計算は止まり、\ **計算の出力は一切書き出されません**\ 。
メッセージはドレッシングのガードの対処法と\ ``This happened in the final
susceptibility pass of the bond archive; set longitudinal_bond_output_full = false
to skip that pass.``\ で終わります。\ ``longitudinal_bond_output_full = false``\ に
すれば、同じ入力で標準の出力が書き出されます（自己無撞着計算はアーカイブに依存
しません）。

**メンバー。** 次元の記号: :math:`n_d = 2N`\ （\ :math:`N`\ は\ ``norb_phys``\ ）、
:math:`N_D = B n_d^2`\ 、\ :math:`n_{\rm vol}`\ は\ ``cell_shape``\ の積（波数ベクトルの
数）、\ :math:`n_\sigma`\ はパックのレイアウトの\ :math:`S_z`\ セクター
:math:`\sigma \in \{0, +1, -1\}`\ の大きさで、\ :math:`n_0 = 2BN^2`\ 、
:math:`n_{+1} = n_{-1} = BN^2`\ です。スロット\ :math:`(m; x, y)`\ （ボンド\ :math:`m`\ 、
スピンブロックのモード\ :math:`x, y`\ 。\ :math:`x < N`\ で\ :math:`S_z = +1/2`\ ）の
セクターは\ :math:`\sigma = S_z(x) - S_z(y)`\ です。

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - メンバー
     - 内容
   * - ``bond_archive_schema``\ 、\ ``spin_orbital``
     - ``4``\ （整数）、\ ``True``
   * - ``index_convention``\ 、\ ``index_order``\ 、\ ``freq_axis``
     - ``"spin_block"``\ 、\ ``"bond_major_pair_code_slot"``\ 、
       ``"uniform_boson_centered"``\ （一様なボソン格子全体。添字
       :math:`l = 0, \dots, n_{\rm mat} - 1`\ が\ :math:`i\nu = i(2l - n_{\rm mat})\pi T`\ で、
       :math:`l = n_{\rm mat}/2`\ が\ :math:`\nu = 0`\ ）
   * - ``block_layout``
     - ``"dense"``\ または\ ``"sz_packed"``\ 。計算のレイアウト
       （上の\ :ref:`レイアウト <flex_so_bond_layout>`\ ）
   * - ``sz_sector_order``\ 、\ ``sz_sector_offsets``\ 、\ ``sz_sector_index``
       （パックのレイアウトのみ）
     - セクターの対応表。\ ``sz_sector_order``\ はセクターの格納順
       ``["0", "+1", "-1"]``\ （文字列の\ ``(3,)``\ ）。\ ``sz_sector_offsets``\ は int64 の
       ``(4,)``\ で、セクターの大きさの累積和\ :math:`[0, n_0, n_0 + n_{+1}, N_D]`\ 。
       ``sz_sector_index``\ は int64 の\ :math:`(N_D,)`\ で、パックした各位置の密なスロット
       :math:`I = m n_d^2 + x n_d + y`\ （セクターをこの順に連結し、セクター内は昇順）。
       ブロック\ ``<name>@<σ>``\ は、密な配列の行と列
       ``sz_sector_index[sz_sector_offsets[s]:sz_sector_offsets[s + 1]]``\ を持ちます
       （\ :math:`s`\ は\ ``sz_sector_order``\ での\ :math:`\sigma`\ の位置）
   * - ``bond_archive_layout``
     - ``"npz"``\ または\ ``"sidecar"``
   * - ``norb_phys``\ 、\ ``nd``\ 、\ ``nmat``\ 、\ ``B``\ 、\ ``cell_shape``\ 、\ ``beta``\ 、
       ``types``
     - 次元、逆温度、相互作用の種類（重複なしで整列）
   * - ``Gamma_bond``\ （密）または\ ``Gamma_bond@0``\ 、\ ``Gamma_bond@+1``\ 、
       ``Gamma_bond@-1``\ （パック）
     - :math:`\Gamma_B`\ 。複素数の\ :math:`(n_{\rm vol}, N_D, N_D)`\ または
       :math:`(n_{\rm vol}, n_\sigma, n_\sigma)`\ 。常にインデックスに格納されます
   * - ``chi_w``\ （密）または\ ``chi_w@0``\ 、\ ``chi_w@+1``\ 、\ ``chi_w@-1``\ （パック）
     - 最終の Green 関数の\ :math:`\chi_B`\ 。複素数の
       :math:`(n_{\rm mat}, n_{\rm vol}, N_D, N_D)`\ または
       :math:`(n_{\rm mat}, n_{\rm vol}, n_\sigma, n_\sigma)`\ 。インデックス内
       （\ ``"npz"``\ ）か、サイドカーファイル（\ ``"sidecar"``\ ）
   * - ``<block>_file``\ 、\ ``<block>_nbytes``\ （サイドカーのレイアウト。\ ``chi_w``\ の
       ブロックごとに1組）
     - サイドカーのファイル名\ ``<block>.<archive_nonce>.npy``\ （インデックスの
       ディレクトリで解決）と、そのバイト数
   * - ``archive_nonce``
     - 32 文字の小文字16進数。書き出しのたびに新しくなり、すべてのサイドカー名に
       含まれます
   * - ``green_file``\ 、\ ``green_layout``
     - インデックスのディレクトリからの対となる green ファイルの相対パス（\ ``..``\ を
       含まない）、\ ``"b_f_k_o_o_v1"``
   * - ``momentum_convention``\ 、\ ``wavevector_unit``\ 、\ ``wavevector_index``
     - すべての chiq/chi0q ファイルと同じ運動量のマーカー（\ :ref:`subsec:chiq_rpa`\ ）。
       ``"e_plus_ikR"``\ 、浮動小数点数の\ ``(3, 3)``\ 、int64 の\ :math:`(n_{\rm vol}, 3)`
   * - ``scf_converged``
     - 自己無撞着計算が収束したか（bool）
   * - 来歴
     - バージョン 2 のメンバー（\ :ref:`sc_so_archive_checks`\ ）。
       ``producer_stage = "flex_so_bond"``\ 、\ ``fp_capability = "so_bond"``\ 、
       ``fp_resolved_topology``\ 、\ ``delta_r``\ 、\ ``reverse``\ 、
       ``slot_convention``\ 、\ ``max_shells``\ 、および最終状態の\ ``fp_green``\ と
       ``state_*``
   * - ``hf_double_counting``\ 、\ ``sigma_hf_dc``\ 、\ ``hf_dc_mu0``\ 、
       ``hf_dc_n0``\ 、\ ``fp_hf_dc``
     - ``flex_hf_double_counting``\ が\ ``"none"``\ 以外のときだけ。計算の二重計数補正
       （\ :ref:`sigma.npz <flex_sigma_npz>`\ ）とそのダイジェスト
   * - ``rpa_past_pole``\ 、\ ``rpa_pole_indicator_spinful``\ 、
       ``rpa_pole_q_spinful``
     - 極を超えたときだけ（上の「極の検査」）
   * - ``longitudinal_bond_device``\ 、\ ``longitudinal_bond_guard_method``\ 、
       ``longitudinal_bond_guard_exact``\ 、\ ``longitudinal_bond_nb``\ 、
       ``longitudinal_bond_store_resident``
     - 条件付き。デバイスで計算した計算が書き出したアーカイブにだけあります（0 次元。
       :ref:`flex_so_bond_gpu`\ の「実行メンバー」）。これらがないことがホストでの計算を
       意味するのは、この版以降に書き出したアーカイブについてだけです（以前のアーカイブは
       これらを持ちません）。読み込み側は、これらがあってもなくてもアーカイブを受け付けます

``chibar_w``\ （裸の\ :math:`\bar\chi_B`\ ）は FLEX では書き出しません。読み込み側は、
あれば受け付けます（\ ``has_slot("chibar_w")``\ ）。ログには、この経路のすべての計算と同じく\ ``chibar_w archive:
none``\ が出ます。

**読み込み。** Python のコードからは、アーカイブを関数
``hwave.solver.so_bond_archive.load_so_bond_archive(path, *, run_band, run_state,
run_interaction, run_bond)``\ で読みます。4つのキーワード引数は、読み込む側の計算の
バンドの表、状態、コンパイルした相互作用、ボンドの入力（フィンガープリント検査の
入力）です。これらはアーカイブを読むソルバー側（\ ``hwave_sc``\ の動的なボンド経路）が作るもので、
手で書くものではありません（スクリプトでメンバーを見るには下の「手で中身を見る」を参照）。この関数が返すオブジェクトは次を持ちます。

- ``layout``\ （格納したスロットのレイアウト、\ ``"dense"``\ または\ ``"sz_packed"``\ ）、
  ``bond_archive_layout``\ 、次元\ ``B``\ 、\ ``nd``\ 、\ ``nmat``\ 、\ ``nvol``\ 、
  ``green_path``\ （対となる green ファイル）、\ ``scf_converged``\ （bool。FLEX の
  自己無撞着計算の収束フラグ）、\ ``rpa_past_pole``\ （アーカイブが極のメンバーを持つとき、
  すなわち最終の感受率が静的な RPA 極を超えていて物理的な状態を表さないときは
  ``True``\ 、それ以外は\ ``None``\ ）。
- ``has_slot(name)``\ : ペイロード\ ``name``\ （\ ``"Gamma_bond"``\ 、\ ``"chi_w"``\ 、
  ``"chibar_w"``\ ）が格納されているか。
- ``read_slot(name, *, want=None, l0=None, l1=None)``\ : ボソンの添字
  :math:`l_0 \le l < l_1`\ のペイロード\ ``name``\ （\ ``l0``\ の未指定は 0、\ ``l1``\ の
  未指定は\ ``nmat``\ 。\ ``Gamma_bond``\ は振動数の軸を持たず、どちらも受け付けません）。
  ``want = None``\ は格納したレイアウトを、\ ``"dense"``\ は complex128 の ndarray
  :math:`(\dots, N_D, N_D)`\ を、\ ``"sz_packed"``\ は\ ``hwave.solver.so_bond.PackedArrays``
  （その\ ``blocks``\ は\ ``"0"``\ 、\ ``"+1"``\ 、\ ``"-1"``\ の順の3つの complex128 の
  セクターブロック\ :math:`(\dots, n_\sigma, n_\sigma)`\ のタプル）を返します。パックのアーカイブを
  密で読むとセクター外は厳密な 0 で埋まります。密なアーカイブをパックで読むとき、要求した
  断面にセクター外のゼロでない成分があれば拒否されます（メッセージは測った漏れを示します）。
  呼ぶたびにファイルを開き直し、写しを返します（サイドカーはメモリマップし、断面だけを
  読みます）。

ペイロードの配列を読む前に、この関数は次の順で検査します。

1. インデックスが読める npz アーカイブであること（そうでなければ\ ``'<path>' cannot be
   read as an npz archive (<error>); re-run FLEX to regenerate the bond archive.``\ 。
   単一の\ ``.npy``\ 配列はスピン軌道ボンドアーカイブではないとして拒否されます）。
2. マーカー\ ``bond_archive_schema = 4``\ と\ ``spin_orbital = True``\ 、次元とその関係
   （\ ``nd = 2 norb_phys``\ 、\ ``B``\ が\ ``delta_r``\ の行数、\ ``nmat``/``beta``\ が
   その\ ``state_*``\ の写しに等しい、\ ``cell_shape``\ が\ ``prov_cell_shape``\ に等しい）。
3. ファイル（どれも開く前に）: インデックスが記録するサイドカーがシンボリックリンクで
   ないこと（\ ``'<archive>': the sidecar file '<name>' is a symbolic link; the reader
   reads sidecars only as regular files next to the index (copy the file in place of
   the link, or re-run FLEX).``\ ）、およびすべてのサイドカーと対となる green ファイルが、
   シンボリックリンクをたどった先で、サイドカーはアーカイブのディレクトリの中に、green
   ファイルはその中かその下にあること
   （\ ``'<archive>': the <what> '<name>' resolves to '<real>', outside the archive
   directory '<dir>'; keep the index, its sidecars and the companion green file in
   that directory (the green file may be below it), or re-run FLEX.``\ 。\ ``<what>``\ は
   ``sidecar file``\ または\ ``companion green file``\ ）。アーカイブのディレクトリ自体は
   リンク経由でもよく、対となるファイルは、その中かその下に解決されるリンクやリンクした
   サブディレクトリの中にあってもかまいません。
4. 構造を1回で: 来歴、ペイロードの npy ヘッダー（インデックス内またはサイドカー）の
   dtype、階数、大きさ。サイドカーではファイル名（ディレクトリ部分がなく、アーカイブの
   ノンスを含む）と大きさ（ファイルの大きさ = ``<block>_nbytes`` = ヘッダーとデータの和）。
5. 表のスキーマ 4 のメンバー。
6. 対となる green ファイルが存在し、読める npz アーカイブであること（\ ``companion green
   file '<green>' named by '<archive>' cannot be read as an npz archive (<error>); keep
   the archive, its sidecars and the green file together, or re-run FLEX.``\ ）。
7. 対となる green ファイルの構造と、計算との整合性。
8. アーカイブと計算との整合性、および対となるファイルの Green 関数のダイジェストに対する
   アーカイブの\ ``fp_green``\ 。

整合性の検査は\ :ref:`sc_so_archive_checks`\ と同じで、アーカイブは同一の状態点
（\ ``Nmat``\ を含む）でのみ再利用されます。対となるファイルが別の Green 関数に置き換え
られたアーカイブは\ ``fp_green``\ の検査で拒否されます。\ ``read_slot``\ は呼ぶたびに
ファイルを開き直します。読み込み側が使っている間は、アーカイブ（およびそのサイドカーや
green ファイル）を書き換えたり置き換えたりしないでください。

*手で中身を見る。* 読み込む側の計算なしでメンバーを見るには、インデックスを
``numpy.load``\ で開きます。このときは上の検査は一切行われません。\ ``chi_w``\ のブロックは、
インデックスのメンバー（\ ``"npz"``\ ）か、その\ ``<block>_file``\ メンバーが指定する
サイドカーファイル（\ ``"sidecar"``\ 。インデックスのディレクトリで解決）のどちらかです。

.. code-block:: python

   import os
   import numpy as np

   path = "output/longitudinal_bond.npz"
   with np.load(path, allow_pickle=False) as z:
       print(z["archive_nonce"], z["block_layout"], z["bond_archive_layout"])
       dense = str(z["block_layout"]) == "dense"
       for block in ["chi_w"] if dense else ["chi_w@0", "chi_w@+1", "chi_w@-1"]:
           if block in z.files:                   # "npz": in the index
               a = z[block]
           else:                                  # "sidecar": <block>_file
               side = os.path.join(os.path.dirname(path), str(z[block + "_file"]))
               a = np.load(side, mmap_mode="r", allow_pickle=False)
           print(block, a.shape, a.dtype)

**移動と再実行。** インデックス、サイドカー（あれば）、対となる green ファイルはまとめて
扱ってください。\ ``green_file``\ とサイドカー名はインデックスのディレクトリからの相対パスなので、
これらのファイルは、green ファイルを\ ``green_file``\ が記録する相対パスに保ったまま、
まとめてどのディレクトリにも移せます。サイドカーは通常のファイルとしてコピーしてください
（シンボリックリンクは拒否されます。上の「読み込み」を参照）。対となるファイルがないと
拒否されます: ``companion green file '<green>' named by '<archive>' is missing (keep the
archive, its sidecars and the green file together, or re-run FLEX)``\ 。インデックスが
記録するサイドカーを調べるには、そのレイアウトと、記録されたサイドカーのファイル名
（\ ``<block>_file``\ メンバー）を表示します（\ ``"npz"``\ のアーカイブにはありません。
``"sidecar"``\ のレイアウトでは、名前はどれも\ ``<block>.<archive_nonce>.npy``\ です）。

.. code-block:: bash

   python -c "import numpy as np; z = np.load('output/longitudinal_bond.npz'); print(z['bond_archive_layout'], [str(z[k]) for k in z.files if k.endswith('_file') and k != 'green_file'])"

.. warning::

   同じディレクトリでのコピーはバックアップになりません。コピーしたインデックスは同じ
   サイドカーと同じ green ファイルを参照します。そのディレクトリで FLEX を実行し直すと
   green ファイルが上書きされるので、コピーは自分を作ったのではない Green 関数を参照する
   ことになり、\ ``load_so_bond_archive``\ はこれを拒否します（\ ``fp_green mismatch``\ ）。
   コピーが参照するサイドカーは、別のインデックスが参照しているので残されます。
   隠しファイルのコピー（たとえば\ ``.backup.npz``\ ）でも同じです。書き出し側自身の
   一時ファイルを除き、ディレクトリ内のすべての\ ``*.npz``\ がインデックスの候補として
   扱われます。アーカイブを保存するには、インデックス、サイドカー（サイドカーのレイアウト
   のとき、\ ``*.<archive_nonce>.npy``\ ）、green ファイルを別のディレクトリにコピーしてください。

同じパスへの再実行は、インデックスを置き換えてから、置き換えたアーカイブのサイドカーを
削除します。ただし、新しいインデックスやディレクトリ内の他のスキーマ 4 のインデックス
（隠しファイルの名前も含む）が参照しているものは除きます。また、そこにある\ ``*.npz``\ が
読めないか不正なインデックスであるときは、古いサイドカーをすべて残します。
調べないのは書き出し側の一時ファイル（インデックス\ ``<stem>.npz``\ に対する
``.<stem>.<pid>-<8 桁の16進数>.tmp.npz``\ ）だけです。INFO が1行それらを示します:
``spin-orbital bond archive '<path>': removed <n> sidecar file(s) of the archive it
replaced: <names>; kept <k> (named by another index, a malformed candidate or this
one): <names>; kept by: <files>``\ 。同じステムにある非スピン軌道のボンドアーカイブの
サイドカー（\ ``<stem>_chi_s_w.npy``\ 、\ ``<stem>_chi_c_w.npy``\ ）は、残すものとして
示され、削除されません。異常終了した計算が残したファイル（どのインデックスも参照
しないサイドカー）も削除されません。削除の失敗は、フルパスを示す WARNING 1つです
（\ ``... could not remove the old sidecar file '<path>' (<error>); remove it by hand
if no other archive uses it.``\ ）。削除の段階全体が失敗したときも新しいアーカイブは
完全で、WARNING 1つがそれを示します: ``spin-orbital bond archive '<path>': the removal
of the replaced archive's sidecar files failed (<error>); the new archive is
complete; remove stale sidecar files by hand if no other archive uses them.``

green ファイルを書き出してアーカイブを書き出さない再実行（\ ``longitudinal_bond_output_full =
false``\ 、または\ ``IterationMax = 0``\ ）は、何も削除しません。設定した
``[file.output] longitudinal_bond``\ のファイルがその green ファイルを参照するスピン軌道の
インデックスであれば、それはサイドカーとともにディスクに残され、もう green ファイルと
一致しない可能性があります。計算はこれを WARNING 1つで示します: ``spin-orbital bond archive '<path>':
this run wrote the green file '<green>' but no bond archive
(longitudinal_bond_output_full = false or IterationMax = 0); the earlier archive at
'<path>' names this green file as its companion, so it and its sidecar files are left in
place; they may be stale, and load_so_bond_archive refuses them when the new green file
differs; remove them by hand or re-run with longitudinal_bond_output_full = true.``

**書き出しが失敗したとき。** ``green.npz``\ とインデックスは、それぞれのディレクトリで
まず一時的な名前に書き出され、名前の変更で確定されます。先に green ファイル、次に
インデックスです。2回の名前の変更は1つの不可分な操作ではないので、失敗した書き出しは
次のいずれかを残します。

- 前の組: green の確定より前に失敗したとき（新しいサイドカーと一時ファイルは削除
  されます）。
- 新しい組: 2回の名前の変更がどちらも成功したとき（その後の古いサイドカーの削除の
  失敗がこれを壊すことはありません）。
- インデックスのない新しい\ ``green.npz``\ : インデックスの確定に失敗したとき。前の
  インデックスは削除されます（WARNING ``spin-orbital bond archive '<path>': writing the
  new index failed after the companion green file '<green>' was replaced; the
  previous index was removed so that no archive names a different Green function
  (<error>).``\ ）。削除されたインデックスのサイドカーは、どのインデックスも参照
  しない孤立したファイルとして残ることがあります。

2回の名前の変更の間の異常終了や、前のインデックスの削除の失敗（WARNING ``... and the
previous index could not be removed (<error>); it names a different Green function,
so load_so_bond_archive refuses it; remove it or re-run FLEX.``\ ）は、別の Green 関数の
green ファイルの隣に古いインデックスを残すことがあります。\ ``load_so_bond_archive``\ は
これを\ ``fp_green mismatch``\ のメッセージで拒否します。失敗した書き出しの後片付けが
失敗したときは、フルパスを示す WARNING 1つです（\ ``spin-orbital bond archive: could
not remove '<path>' while cleaning up after a failed write (<error>); remove it by
hand.``\ ）。

``sigma.npz``\ 、\ ``chi0q.npz``\ 、\ ``chiq.npz``\ は、入出力の失敗に対してすべての FLEX
計算と同じ振る舞いをします（失敗の前に書いた出力は残ります）。green の確定より前に
失敗したあとは、新しい sigma、chi0q、chiq が前の green とアーカイブの組の隣に置かれる
ことがあります。それぞれが自分の\ ``fp_green``\ を持つので、それらを比較する読み込み側は
この混在を拒否します。上の「出力を一切書き出さない」規則（「パスでの拒否」）が対象と
するのは、パスでのドレッシングのガード（\ ``longitudinal_bond_cond_tol``\ ）による拒否だけです。1つのディレクトリに同時に書き出す複数の計算には
対応していません。

.. note::

   **残るリスク。** アーカイブはサイドカーのペイロードのハッシュを持ちません。大きさと
   ヘッダーが同じ別の\ ``.npy``\ ファイルを、このアーカイブのノンスの名前に変えたものは
   検出されません。アーカイブを移したり共有したりするときは、ファイルシステムの
   ツール（たとえば\ ``sha256sum``\ ）でファイルのチェックサムを記録して比較して
   ください。

この読み込み関数と他の読み込み側の拒否メッセージは、\ :ref:`sc_so_archive_checks`\ の
トラブルシューティングの表にあります。


.. _flex_bond_pairing_tutorial:

bond 分解頂点によるペアリング固有値
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

ボンド分解チャネルを持つ Hartree-Fock FLEX 計算（前述の
``longitudinal_bond_channels = true``\ ）がドレスドグリーン関数を
生成した後は、自己エネルギーが使ったのと同じボンド分解して
振動数に依存する対形成バーテックスを用いて線形化 Eliashberg 方程式を
解くことができます -- :ref:`動的振動数の節 <sc_dynamic_frequency>`
のオンサイトの\ ``chiq_s.npz`` / ``chiq_c.npz``\ バーテックスの
代わりに用います。インプロセスの経路に必要なのはこれだけです。
動的ボンドアーカイブ\ ``longitudinal_bond.npz``\ （スキーマ3）は
``longitudinal_bond_output_full = true``\ を指定したときにのみ
書き出され、``hwave_sc``\ を経由する後処理の経路でのみ必要になります。
このカーネルに到達する経路は2つあり、どちらも
同じ配列からカーネルを構築するため、一様松原格子上では丸め誤差の
範囲で一致します:

- **インプロセス** 、FLEX の計算自身の最後に実行: FLEX の入力に
  ``[mode.param] longitudinal_bond_pairing = "singlet" | "triplet" |
  "both"``\ を設定します。\ ``longitudinal_bond_channels = true``\ と
  ``IterationMax >= 1``\ が必要です。同じ入力ファイルの
  ``[eliashberg]``\ テーブル（省略可能）でソルバーを設定します
  （各キーは\ ``hwave_sc``\ と全く同じデフォルト値を取ります。
  ``solver_mode``\ の既定はどちらも\ ``"eigenvalue"``\ です）。
  ``pairing_type``\ はここでは拒否されます（チャネルは
  ``longitudinal_bond_pairing``\ で選択されます）。\ ``gpu`` /
  ``gpu_required`` / ``bond_channels`` / ``chi0q_mode`` / ``frequency`` /
  ``flex_bond_archive`` / ``bond_green`` / ``bond_max_shells``\ は
  INFO ログとともに無視されます -- 対形成ステップは再読み込みした
  アーカイブではなく、FLEX の計算自身のバックエンドとデータの上で
  動作します。リクエストしたチャネルごとに\ ``eliashberg_bond_<type>.npz``\ ・
  ``gap_bond_<type>.dat``\ ・\ ``eigenvalue_bond_<type>.dat``\ を、
  全ての FLEX 出力ファイルの **後** に書き出すため、対形成ステップの
  失敗が FLEX の結果を損なうことはありません。
- **後処理** 、``hwave_sc``\ を経由: 別の\ ``hwave_sc``\ 入力で
  ``[eliashberg] bond_channels = true``\ と\ ``frequency =
  "dynamic"``\ ・\ ``chi0q_mode = "flex"``\ を設定し、
  ``[file.input] path_to_flex_output``\ に FLEX 計算の出力ディレクトリを
  指定します。その FLEX 計算が\ ``longitudinal_bond_output_full =
  true``\ で（アーカイブはこの場合にのみ書き出されます）、かつ
  アーカイブスキーマ3を書き出すバージョンで実行されている必要が
  あります -- 古いスキーマ1のアーカイブは再計算を求めるメッセージと
  ともに拒否され、スキーマ2のアーカイブは、宣言されたオフサイト相互作用が
  実行時の格子上で\ :math:`R \to -R`\ について対称な場合にのみ
  受け付けられます。1回の実行につき1つのチャネル
  （``[eliashberg] pairing_type``\ ）のみを解き、オンサイトの動的
  ソルバーと同じファイル名（``gap_dynamic.npz``\ ・\ ``gap.dat``\ ・
  ``eigenvalue.dat``\ ）で書き出します。

.. note::

   どちらの経路も、静的な\ ``hwave_sc``\ のボンド経路
   （\ ``frequency = "static"``\ 、\ :ref:`sc_bond_channels_static`\ ）も、
   ``norb``\ を制限しません。多軌道の結果の検証方法はそこにある適用範囲の記述を
   参照してください（issue #239）。

完全なキー集合は\ :ref:`出力リファレンス
<subsec:eliashberg_bond_outputs>`\ を、ボンド固有のキーは
:ref:`設定ファイルリファレンスの eliashberg 節
<eliashberg_bond_dynamic_config>`\ を、ソルバー全般の設定は
:ref:`動的振動数の節 <sc_dynamic_frequency>`\ を参照してください。

メモリと IR 基底
""""""""""""""""""""""""""""""""

アーカイブの主要な2つのメンバー\ ``chi_s_w``\ と\ ``chi_c_w``\ は、
それぞれ\ ``Nmat * nvol * ND**2 * 16``\ バイト（複素128ビット。
``ND = B * norb**2``\ 、\ ``B``\ は FLEX の計算が保持したボンド
チャネル数でチャネル0がオンサイト項）です。したがってアーカイブ
全体はおよそ\ ``2 * Nmat * nvol * ND**2 * 16``\ バイトになり、これは
前述の\ ``longitudinal_bond_output_full = true``\ がすでに FLEX の
計算自身の常駐メモリに加えているのと同じバッファ2つ分です。インプロセスの
経路のみを使う場合は\ ``longitudinal_bond_output_full``\ を
``false``\ のままにしてください。アーカイブは後処理の経路のためだけに
書き出されるものであり、多軌道モデルではディスク上で数十 GB に
なります。対形成カーネルは
さらに独自の作業領域（対バブル・持ち上げたバーテックスブロック・
固有値ソルバーのベクトル）を必要とします。2つの代表的なモデルに
ついての実測値です（CuO2型: :math:`B=5`\ 、``norb``\ =3、``ND``\ =45、
``nvol``\ =1024、``Nmat``\ =1024、``num_eigenvalues``\ =10。単一バンド:
:math:`B=5`\ 、``norb``\ =1、32x32格子、``Nmat``\ =1024）:

.. list-table::
   :header-rows: 1
   :widths: 46 27 27

   * - 量
     - CuO2型 (GB)
     - 単一バンド (GB)
   * - ディスク上の動的アーカイブ (``chi_s_w`` + ``chi_c_w``)
     - 68
     - < 1
   * - インプロセス・一様格子・持ち上げたバーテックスブロック
       (``B**2``\ ブロック)
     - 34
     - < 1
   * - インプロセス・一様格子・\ ``"stream"``\ 残留方式のデバイス
       メモリ（A100 1台。1回の matvec = FLEX と同規模の1回の転送、
       15〜30 秒）
     - ~8.3
     - < 1
   * - インプロセス・IR（:math:`L_B \approx 80`\ ）のデバイスメモリ
       （持ち上げたブロックが支配的。全て収まり、matvec は数秒）
     - ~2.7
     - < 1
   * - 後処理・一様格子・カーネル前のホストメモリ
       （アーカイブメンバー1個 + バーテックスアキュムレータ）
     - ~68
     - < 1
   * - 後処理・IR・\ ``finish``\ 前のホストメモリ
       （アーカイブメンバー1個 + IR 係数）
     - ~39
     - < 1

``[mode.param] longitudinal_bond_half_grid = true``\ とすると、FLEX のブロック
ストアは非負のボソン振動数\ ``Nmat/2 + 1``\ 個だけを保持します。プロセス内
ペアリングはこのストアの 2 つのスロット（バブルと、一様グリッドのバーテックスを
受け取るスロット）を計算の最後まで残しますが、その両方が半分になり、カーネルは
各バーテックスブロックを読み出すときに残りの振動数を再構成します。\ ``ND`` = 36、
``nvol`` = 1024、\ ``Nmat`` = 1024 では、2 つのスロットは 40.5 GiB ではなく
20.3 GiB になります。アーカイブ、事前変換したカーネルブロック、IR 係数は
変わりません。

ここでの GB は\ :math:`10^9`\ バイトを意味します。一方、上限を指定する
キー\ ``bond_memory_cap_gb``\ は2進の GiB（:math:`1024^3`\ バイト。
約7%大きい単位）です。上の数値からこのキーを設定する際は、その差を
考慮してください。

``B**2``\ 個の持ち上げたブロック（後処理の場合はアーカイブメンバー）が
メモリに収まらないモデルでは、``[eliashberg] matsubara_basis =
"ir"``\ を設定してください。IR 基底は\ ``Nmat``\ 点の松原軸をその
スパースサンプリングノード（通常50〜100点）で置き換え、上記の
周波数軸に関わる各行をおよそ\ ``Nmat / L``\ 分の1に縮小します。
オプションの `sparse-ir <https://sparse-ir.readthedocs.io>`_
パッケージが必要です（``pip install -U "sparse-ir>=2.1.5" "pylibsparseir>=0.10"``\ ）。
``[eliashberg] bond_memory_cap_gb``\ でこの経路のホスト側を明示的に
制限できます（既存の静的ボンド経路と同名のキーを再利用します）。
ストリーミング残留方式でも収まらない場合、インプロセスの経路は
最初の FLEX 写像の **前** に拒否し（長時間の FLEX 計算が事後の
確保失敗によって失われることはありません）、後処理の経路は
完全なメモリテーブルとともに拒否します。カーネルは残留方式
（``"device"``\ ・\ ``"host"``\ ・\ ``"stream"``\ 、すなわち
バーテックスブロックをデバイス上に置く・ホスト上に置く・適用ごとに
再構築する）を、デバイスとホストの空きメモリおよび
``bond_memory_cap_gb``\ から自動的に選択します。選択された方式は
出力に\ ``bond_residency``\ として記録されます。

単一バンドの例（両方の経路）
""""""""""""""""""""""""""""""""""""""

オンサイト\ :math:`U = 2t`\ と最近接\ :math:`V = t/4`\ を持つ
32x32正方格子（ホッピングの値は\ ``-1.0``\ 、すなわち\ :math:`t = 1`\ ）、
``Nmat`` 1024 で、両方のペアリングチャネルをインプロセスで解く例です:

.. code-block:: toml

   [mode]
     mode = "FLEX"
     calc_scheme = "general"
   [mode.param]
     T = 0.02
     filling = 0.45
     CellShape = [32, 32, 1]
     SubShape = [1, 1, 1]
     Nmat = 1024
     IterationMax = 100
     mixing_scheme = "anderson"
     anderson_depth = 8
     Mix = 0.2
     EPS = 8
     flex_hartree_fock = true
     longitudinal_bond_channels = true
     longitudinal_bond_output_full = true   # 後述の hwave_sc の経路のためだけに必要。インプロセスのみの計算では省略してください
     longitudinal_bond_pairing = "both"
   [file.input]
     path_to_input = "."
   [file.input.interaction]
     path_to_input = "."
     Geometry = "geom.dat"
     Transfer = "transfer.dat"
     CoulombIntra = "coulombintra.dat"
     CoulombInter = "coulombinter.dat"
   [file.output]
     path_to_output = "output"
     sigma = "sigma"
     green = "green"
     chiq = "chiq"
     longitudinal_bond = "longitudinal_bond.npz"
     energy = "energy.dat"
   [eliashberg]
     solver_mode = "eigenvalue"
     num_eigenvalues = 6

.. code-block:: bash

   $ hwave input.toml

これにより\ ``output/``\ に\ ``eliashberg_bond_singlet.npz`` /
``gap_bond_singlet.dat`` / ``eigenvalue_bond_singlet.dat``\ と、
``triplet``\ の対応するファイルが書き出されます。同じアーカイブを
後処理の経路で解く場合（例えば FLEX を再実行せずに基底を比較したい
場合）は、上記の FLEX 入力を一度実行し（後処理の経路のみが目的
なら\ ``longitudinal_bond_pairing``\ は\ ``"none"``\ のままでも
構いません）、続けて\ ``hwave_sc``\ で2つ目の入力を実行します:

.. code-block:: toml

   [mode]
     mode = "SC"
   [mode.param]
     T = 0.02
     CellShape = [32, 32, 1]
     SubShape = [1, 1, 1]
     Nmat = 1024
     filling = 0.45
   [file.input]
     path_to_flex_output = "output"
   [file.input.interaction]
     path_to_input = "."
     Geometry = "geom.dat"
     Transfer = "transfer.dat"
     CoulombIntra = "coulombintra.dat"
     CoulombInter = "coulombinter.dat"
   [file.output]
     path_to_output = "output_sc"
   [eliashberg]
     chi0q_mode = "flex"
     frequency = "dynamic"
     bond_channels = true
     pairing_type = "singlet"
     solver_mode = "eigenvalue"
     num_eigenvalues = 6

.. code-block:: bash

   $ hwave_sc input_sc.toml

どちらも一様格子上では、先頭固有値とギャップが丸め誤差の範囲で
一致します。先頭固有値は singlet が 0.3160、triplet が 0.0542 です。FLEX は 19 反復で
収束し、CPU 4 コアで数分、メモリは約 6 GB を要します。\ :math:`U = 4t`\ 、\
:math:`V = t`\ では、裸のバブルがスピン不安定性を越えているため、同じ入力は最初の反復で
``BondConditioningError``\ により停止します。

``/proc/meminfo``\ のないシステム（macOS）では、\ ``psutil``\ をインストールするか、
``[eliashberg] bond_memory_cap_gb``\ を指定してください。どちらもない場合は利用可能な
メモリが 8 GiB と仮定され、この例は最初の反復の前に拒否されます。

.. note::

   ``hwave_sc``\ は、``pairing_type``\ が何であっても
   ``gap_dynamic.npz``\ をこの固定の名前で書き出します
   （``[eliashberg] output_gap`` / ``output_eigenvalue``\ で名前を
   変更できるのはテキストファイルの\ ``gap.dat`` / ``eigenvalue.dat``
   だけです）。singlet と triplet のチャネルは異なる2つの
   ``path_to_output``\ ディレクトリに出力してください。さもないと
   2回目の実行が1回目のアーカイブを上書きします。

IR 基底での3軌道の例
""""""""""""""""""""""""""

ボンド分解した動的アーカイブが一様格子のメモリに収まらないモデル
（例えば CuO2型の3軌道モデル）では、FLEX 入力の\ ``[eliashberg]``
テーブルで\ ``matsubara_basis = "ir"``\ を設定します。

後処理の経路も\ ``matsubara_basis = "ir"``\ を受け付けます。ここで
インプロセスの経路を示しているのは、この経路が一様格子のアーカイブを
書き出さないためです。

.. code-block:: toml

   [mode.param]
     ...
     flex_hartree_fock = true
     longitudinal_bond_channels = true
     longitudinal_bond_pairing = "singlet"
   [eliashberg]
     matsubara_basis = "ir"
     ir_keep_static_chi = true
     ir_fit_tol = 0.2
     solver_mode = "eigenvalue"
     num_eigenvalues = 4

``ir_fit_tol``\ （デフォルト 0.5）は、一様格子上のボンドバーテックスを
IR 基底にフィットさせた際の成分ごとの相対残差です。定数項を保持した
（``ir_keep_static_chi = true``\ ）実際の一様 FFT アーカイブでは、
通常 0.1〜0.2 程度の残差になるため、上記のようなより厳しい値は
十分に解像された計算での妥当な検査であり、``Nmat``\ が粗い計算では
緩める必要があるかもしれません。ここでは\ ``ir_keep_static_chi = true``\ を
外さないでください。外すとバーテックスの定数部分がフィットの残差に数えられ、
上の単一バンドの例はデフォルトの\ ``ir_fit_tol``\ でも拒否されます（後処理の経路での
残差は 1.1、このキーを指定すると 0.11）。

.. note::

   バーテックスの瞬時（振動数に依存しない）部分は、IR カーネルには
   厳密な松原和の中間点
   :math:`\tfrac12(F(0^+) - F(\beta^-))`\ として入り、
   :math:`F(0^+)`\ としてではありません。振動数について偶の対振幅に
   対しては両者は一致します（その偶数\ :math:`l`\ の IR 係数は消える
   ためです）。以前の処方はこれに加えて奇振動数成分を偶セクターへ
   写し、逆向きには作用しなかったため、振動数パリティに関して
   ブロック三角であり、スペクトルは同じでした。したがってパリティ
   射影を行った計算の固有値も固有値ソルバーの固有値も変わりませんが、
   固有ベクトルと射影なしの反復は影響を受けていました。この修正が
   取り除くのは、その偽のパリティの漏れ（およびそれに伴う射影の
   無効化——triplet の計算では singlet セクターの値に収束し得ました
   ——と、奇パリティチャネルのギャップ関数への偶パリティ成分の混入）
   です。同じ修正は
   通常のオンサイト動的 IR ソルバーにも適用されます。再実行が必要な
   のはどのような計算かについては\ :ref:`変更に関する注意
   <sc_dynamic_ir_instantaneous>`\ を参照してください。

IR 結果の Nmat 依存性
""""""""""""""""""""""""""""""""""""

一様格子上では2つの経路は丸め誤差の範囲で一致します。一方 IR 基底
では、非零の瞬時バーテックスにより2つは\ :math:`O(\beta /
N_{\rm mat})`\ だけ異なります。一様格子は有限の\ ``Nmat``\ で
振動数に依存しない項の松原和を打ち切るのに対し、IR 表現はそれを
解析的に評価するためです。単一バンド\ :math:`U=4`\ 、\ :math:`V=1`\ 、
4x4のフィクスチャで\ :math:`T=0.5`\ 、ハーフフィリング、
``ir_keep_static_chi = true``\ における実測値:

.. list-table::
   :header-rows: 1
   :widths: 34 33 33

   * - ``Nmat``
     - singlet, 一様 vs. IR
     - triplet, 一様 vs. IR
   * - 64
     - 2.6 %
     - 3.1 %
   * - 128
     - 0.3 %
     - 0.1 %

``Nmat``\ を大きくすると2つは同じ連続極限に収束します。実運用では、
IR の結果をそのまま信頼する前に、自分のモデルの\ ``Nmat``\ における
この差を確認してください（オンサイトの動的ソルバーの IR の節が
推奨するのと同じ手順です）。一様 FFT アーカイブの IR 表現は、上記
とは無関係に、それ自体が\ ``Nmat^-2``\ で減衰するパリティの非対称性
も持ちます（同じフィクスチャで Nmat 64 で 7.6e-3、Nmat 128 で
1.3e-3 と実測）。これが\ ``[eliashberg] parity_leakage_tol``\ の
デフォルトが、一様格子の\ ``1e-8``\ よりも IR 基底で緩い\ ``2e-2``
になっている理由です。

収束していない FLEX 計算での対形成
""""""""""""""""""""""""""""""""""""""""

インプロセスの対形成ステップは、FLEX の SCF ループが収束しなかった
場合でも実行されます（計算コストはすでに払われているため）。
カーネルは **最後の** 写像のドレスされた感受率と **最終** （混合後）の
グリーン関数を組み合わせて用い、WARNING がログに出力され、出力には
``scf_converged = false``\ と\ ``state = "mixed: last-map chi, final
green"``\ が記録されます（収束した計算では代わりに\ ``state =
"last_map_chi / final_green"``\ が記録されます）。これは npz の
メタデータと\ ``eigenvalue_bond_<type>.dat``\ の\ ``#``\ ヘッダー行の
両方に記録されます。このような結果は、自己無撞着な対形成固有値では
なく、SCF ループが辿っていた軌跡の診断値として扱ってください。
``eigenvalue_bond_<type>.dat``\ を読み込むパイプラインでは、値を
利用する前に\ ``# scf_converged=true``\ のヘッダー行（または npz の
``scf_converged``\ キー）を確認してください。あわせて
``# eigen_converged=true``\ 行（\ ``eigen_converged``\ キー）も確認してください（ここでは
空白なしで書かれ、\ ``hwave_sc``\ の静的な\ ``eigenvalue.dat``\ では空白ありで書かれる
ので、空白に寛容な方法で比較してください）。
``solver_mode = "iteration"``\ で収束しないべき乗反復や、チャネル外の状態に収束したべき乗反復は、固有値の代わりに
``NaN``\ と\ ``eigen_converged = false``\ を書き出します。実行内ペアリングの既定
``solver_mode = "eigenvalue"``\ が\ ``NaN``\ を報告するのは次の 2 つの場合です。
密行列フォールバックには大きすぎる演算子で実部最大の求解に失敗したときと、計算した
``num_eigenvalues``\ 個の状態のどれもチャネルに属さないとき（\ ``sector_selection =
"none"``\ 。\ ``num_eigenvalues``\ を増やしてください。\ :ref:`sc_dynamic_channels`\ を参照）です。
以前の版で当時の実行内既定（\ ``"iteration"``\ ）を使い、ログに
``Failed to converge``\ が出ていた結果は、斥力的オンサイトモードの符号なし2周期値
:math:`|\lambda_-|(1-\alpha)/(1+\alpha)`\ を報告しているため、再計算してください。


サンプル 2: 2軌道Hubbardモデル
-----------------------------------------

モデル
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

2番目のサンプルは、軌道間クーロン相互作用とフント結合を含む
**2軌道Hubbardモデル** です:

.. math::

   H = \sum_{\mathbf{k},\alpha,\beta,\sigma}
       \varepsilon_{\alpha\beta}(\mathbf{k})\,
       c^\dagger_{\mathbf{k}\alpha\sigma} c_{\mathbf{k}\beta\sigma}
     + U \sum_{i,\alpha} n_{i\alpha\uparrow} n_{i\alpha\downarrow}
     + V \sum_{i,\alpha<\beta} n_{i\alpha} n_{i\beta}
     - J \sum_{i,\alpha<\beta,\sigma} n_{i\alpha\sigma} n_{i\beta\sigma}

:math:`U = 4.0`, :math:`V = 1.0`, :math:`J = 0.5`,
温度\ :math:`T = 1.0`\ を使用します。

:math:`V`\ の項が\ ``CoulombInter``\ 、\ :math:`J`\ の項が\ ``Hund``\ です。このサンプルには
``Exchange``\ ファイルがないため、フント結合のスピンフリップ部分は含まれません。

入力ファイルの準備
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

サンプルファイルは\ ``docs/ja/source/flex/sample/2orb/``\ にあります。

**パラメータファイル** (``input.toml``):

.. literalinclude:: ../sample/2orb/input.toml

1軌道サンプルとの主な違い:

- ``T = 1.0``: 安定性のための高い温度
- ``IterationMax = 200``: 多軌道系の収束のためのより多い反復回数
- 追加の相互作用ファイル: ``CoulombInter``\ と\ ``Hund``

**格子情報** (``geom.dat``):

.. literalinclude:: ../sample/2orb/geom.dat

単位胞あたり2つの軌道。

**トランスファー積分** (``transfer.dat``):

.. literalinclude:: ../sample/2orb/transfer.dat

軌道内ホッピング (:math:`t = 1.0`) と軌道間混成 (:math:`t' = 0.5`)。

**オンサイト相互作用** (``coulombintra.dat``):

.. literalinclude:: ../sample/2orb/coulombintra.dat

両軌道の軌道内クーロン\ :math:`U = 4.0`\ 。

**軌道間クーロン** (``coulombinter.dat``):

.. literalinclude:: ../sample/2orb/coulombinter.dat

軌道間クーロン\ :math:`V = 1.0`\ 。

**フント結合** (``hund.dat``):

.. literalinclude:: ../sample/2orb/hund.dat

フント結合\ :math:`J = 0.5`\ 。


計算の実行
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

    $ cd docs/ja/source/flex/sample/2orb
    $ hwave input.toml

.. code-block:: text

    FLEX iteration 1/200
    FLEX._find_mu_dressed: mu = 0.000000
      convergence: |dSigma|/|Sigma| = 1.000e+00
    FLEX iteration 2/200
    FLEX._find_mu_dressed: mu = 0.000000
      convergence: |dSigma|/|Sigma| = 2.996e-01
    ...
    FLEX iteration 59/200
    FLEX._find_mu_dressed: mu = 0.000000
      convergence: |dSigma|/|Sigma| = 8.345e-07
    FLEX converged after 59 iterations

（粒子ホール対称なハーフフィリング模型のため\ :math:`\mu = 0`\ となります。）


計算結果
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**スピン感受率** :math:`\chi_s(\mathbf{q}, i\nu_0)`:

.. figure:: ../sample/2orb/chi_s.png
   :width: 60%
   :align: center

   2軌道モデルの静的スピン感受率。
   :math:`\mathbf{Q} = (\pi, \pi)`\ のピークはフント結合により増強されており、
   各サイト内での強磁性的な配列を促進しつつ、
   サイト間の反強磁性相関を許容しています。

**自己エネルギー** :math:`\mathrm{Im}\,\Sigma(\mathbf{k}, i\omega_0)`:

.. figure:: ../sample/2orb/sigma_kspace.png
   :width: 60%
   :align: center

   2軌道モデルの自己エネルギー虚部。
   軌道依存のk構造は多軌道系における異なる散乱チャネルを反映しています。

**自己エネルギーの周波数依存性**:

.. figure:: ../sample/2orb/sigma_matsubara.png
   :width: 80%
   :align: center

   2軌道モデルの自己エネルギーの周波数依存性。
   1軌道の場合と比較して大きな振幅は、
   軌道間相互作用による増強された相関を反映しています。


プロット
----------------------------

H-wave と Matplotlib をインストールした環境で実行してください。
サンプルの入力で ``chiq_s.npz`` と ``chiq_c.npz`` の両方が出力されます。
スピンに依存しない FLEX の例では、図とピーク値に
:func:`~hwave.results.read_spin_charge` のボソン周波数ゼロの値を使います。
general 形式のスピン感受率は :math:`\sum_{a,b}\chi^s_{aa,bb}` で、
:math:`a\ne b` の項も含めます。general のコンパクト形式では、読み込み時に
``pair_index`` から密度対 ``(a, a)`` と ``(b, b)`` の位置を求め、同じ和を計算します。
reduced 形式では、上向きスピンのブロックの
全要素を足します。下向きスピンのブロックは同じ内容なので加えません。
電荷感受率にも同じ規約を用います。

上記の図は以下のプロットスクリプトで再現できます:

.. code-block:: bash

    $ cd docs/ja/source/flex/sample
    $ python plot_results.py

または、個々のサンプルディレクトリ内で:

.. code-block:: bash

    $ cd docs/ja/source/flex/sample/1orb
    $ python ../plot_results.py


出力ファイル形式
----------------------------

FLEXソルバーは以下の内容を持つNumPy ``.npz``\ ファイルを生成します:

.. note::

   ``calc_scheme = "general"``\ では、FLEX 計算が出力する全てのアーカイブ
   （``chi0q.npz``\ ・\ ``chiq.npz``\ ・\ ``chiq_s.npz``\ ・
   ``chiq_c.npz``\ ・\ ``sigma.npz``\ ・\ ``green.npz``\ とボンド専用
   アーカイブ）に、各ファイルの内容に加えて後述の2つの来歴フィールド
   ``flex_second_order``\ と\ ``flex_second_order_schema``\ が記録されます。
   :ref:`rpa_chiq_provenance`\ を参照してください。

``chi0q.npz``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``chi0q``: 裸感受率\ :math:`\chi_0(\mathbf{q}, i\nu_m)`,
  形状は reduced スキームでは\ ``(nmat, nvol, nd, nd)``\ 、general スキームでは
  ``(nmat, nvol, norb, norb, norb, norb)``\ （全レイアウト）、または同一サイトの
  ペア空間で解き\ ``chi_full``\ を指定しない計算ではコンパクトな
  ``(nmat, nvol, |P|, |P|)``\ と\ ``chi_orbital_layout = "pairs"``
  （\ :ref:`flex_pair_space`\ を参照）
- ``freq_index``: 松原周波数インデックス
- ``wavevector_unit``: k点ベクトル
- ``wavevector_index``: 波数テーブル

``chiq_s.npz``, ``chiq_c.npz``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``chiq_s`` / ``chiq_c``: スピン / 電荷感受率、
  ``chi0q``\ と同じ形状
- ``chi_convention``: 感受率をどのスピン/電荷頂点と組み合わせるべきか、および
  形状の系統を示すタグ。reduced スキームは\ ``"kuroki"``\ （スピン軌道
  形状、``nd = norb * ns``\ ）、general full-vertex スキームは\ ``"myo"``\
  （orbital-pair 形状\ ``nd = norb^2``\ 。かつて\ ``C(ab,ab)``\ 電荷頂点にあった
  MYO と Kuroki の差は、型別頂点内容の厳密対角化による裁定で解消され、現在は
  両ビルダーは一致します）。Eliashberg ローダー（\ ``hwave_sc``\ ）はこのタグで軌道
  インデックスを解釈します。2軌道系ではスピン軌道次元と orbital-pair 次元が
  一致（ともに\ ``4``\ ）し形状だけでは区別できないため、このタグが必須です。
- ``chi_orbital_layout``: **general** スキームのみが書き出します。値は全レイアウトでは
  ``"acbd"``\ 、\ :ref:`flex_pair_space`\ のコンパクトなレイアウトでは\ ``"pairs"``\ です
  （\ ``ndim``\ ではなくこの値を調べてください）。\ ``"acbd"``\ は、4本の軌道脚を\ ``(a,c)``\ （行）と\ ``(b,d)``\ （列）の
  ペアとしてこの順序で格納していることを表します。reduced スキームの
  ファイルには付きません。これらの軸はスピン軌道\ ``s*norb + a``\ であり4本の
  軌道脚ではないため、loader はスピンブロックを抽出して初めて軌道ペアの
  オブジェクトになるからです。このマーカーは、修正前のgeneralパスが
  同じ\ ``"myo"``\ タグのまま軌道ペアを転置して保存していた（タグだけでは区別
  できない）ファイルを、転置されたペアリング頂点を黙って構成する代わりに
  再生成を促して読み込み拒否するため、また将来レイアウトが変わった場合に
  誤読せず即座に失敗させるために存在します。
- 同一サイトのペア空間で解いた general スキームの計算（\ :ref:`flex_pair_space`\ ）は、
  ``[file.output] chi_full = true``\ でなければ\ ``chi0q``\ 、\ ``chiq_s``\ 、
  ``chiq_c``\ をコンパクトなレイアウト\ ``chi_orbital_layout = "pairs"``\ 、形状
  ``(nmat, nvol, |P|, |P|)``\ で書き出します。\ :ref:`rpa_chiq_pair_space`\ を参照
  してください。

.. _flex_sigma_npz:

``sigma.npz``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``sigma``: 自己エネルギー\ :math:`\Sigma(\mathbf{k}, i\omega_n)`,
  形状\ ``(nblock, nmat, nvol, nd_block, nd_block)``
  (``nblock``\ はスピンブロック数、spin-freeモードでは1)
- ``flex_second_order`` / ``flex_second_order_schema``:
  ``calc_scheme = "general"``\ の計算のみが出力します。有効相互作用の2次
  カーネル（``"local"``\ 。以前の開発版のアーカイブには廃止された\ ``"takimoto"``\ が
  記録されていることがあります。0 次元の\ ``<U8``\ 文字列配列）と、その記録のスキーマ版数（``1``\ ）です。reduced スキーム・RPA のアーカイブ、
  および本キーの導入前（2.0.0 のリリース前の開発版）に出力されたアーカイブには含まれません。
  読み込み側がこれらを
  必須とすることはなく、廃止されたカーネルで作られた\ ``sigma_init``\ も警告付きで
  受理されます。:ref:`rpa_chiq_provenance`\ を参照してください。
- ``sc_vertex_version``: ``3``\ 。issue #232 のボンド配置（オフサイト二体行を、
  その Transfer 行のボンド上に置く）を表します。相互作用が\ ``CellShape``\ の
  格子上で\ :math:`R \to -R`\ について対称でないオフサイト行を宣言している場合
  （\ :ref:`相互作用定義ファイルのページの注意 <rpa_interaction_orientation>`\ を参照）、
  このキーを持たない、またはより古い値を持つ\ ``sigma_init``\ の種は拒否され、
  それ以外の場合は受理されます。
- ``hf_double_counting``\ 、\ ``sigma_hf_dc``\ 、\ ``hf_dc_mu0``\ 、\ ``hf_dc_n0``:
  ``flex_hf_double_counting``\ が\ ``"none"``\ 以外の計算だけが書き出します
  （\ :ref:`flex_hf_double_counting_tutorial`\ を参照）。

  - ``hf_double_counting``: 補正の方式。文字列\ ``"fll_noninteracting"``\ 。
  - ``sigma_hf_dc``: ``sigma_static``\ を作るときに
    :math:`\Sigma_{\rm HF}[\rho[G]]`\ から差し引いた行列
    :math:`\Sigma_{\rm HF}[\rho_0](\mathbf{k})`\ 。複素数で、形状は\ ``sigma_static``\ と
    同じ\ ``(1, 1, nvol, n, n)``\ です。
  - ``hf_dc_mu0``: 基準の密度のフェルミ準位（浮動小数点数）。メッシュ上の最高占有準位と
    最低非占有準位の中点、部分的に占有された準位のエネルギー、または
    ``calc_mu = false``\ のときの\ ``mu``\ です。フィリング一定の計算では、空のバンドなら
    最低準位から 1 を引いた値、満ちたバンドなら最高準位に 1 を足した値です（エネルギーの
    単位）。
  - ``hf_dc_n0``: 基準の密度の占有状態数（浮動小数点数）。波数と軌道についての和で、
    スピンフリーの計算では片方のスピン、スピンフルな計算（\ ``enable_spin_orbital =
    true``\ か、スピンに依存する9列の\ ``Transfer``\ ）では両方のスピンの数です。

.. note::

   軌道ペア転置の修正 *以前* に\ ``calc_scheme = "general"``\ で書き出された
   多軌道の\ ``sigma.npz``\ および\ ``green.npz``\ は軌道非対角成分が誤っており、
   再生成が必要です。``sigma_init``\ の種として、あるいは\ ``bond_green``\ 経由で
   ``hwave_sc``\ に渡しているファイルも対象です。同じ計算の
   ``chiq_s``/``chiq_c``\ は影響を受けません。
   :ref:`移行に関する警告 <flex_general_transpose_fix_ja>`\ を参照してください。

``green.npz``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``green``: ドレスドグリーン関数\ :math:`G(\mathbf{k}, i\omega_n)`,
  ``sigma``\ と同じ形状
- ``flex_second_order`` / ``flex_second_order_schema``: 上の\ ``sigma.npz``
  と同じです。
- ``sc_vertex_version``: 上の\ ``sigma.npz``\ と同じです。同じ条件のもとで、
  ``hwave_sc``\ はより古い\ ``green.npz``\ を拒否します。

``hwave_sc``\ は静的なボンドの経路で、このファイルを\ ``[eliashberg] bond_green``\ により
読むこともできます（\ :ref:`sc_bond_channels_static`\ ）。スピン軌道モードでは、\ ``bond_green``\ の
入力は\ ``longitudinal_bond_channels = true``\ のスピン軌道 FLEX の\ ``green.npz``\ で、
静的・動的どちらのボンド経路でも使えます（\ :ref:`sc_so_bond_green`\ ）。

.. _flex_so_output_files:

スピン軌道計算
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. important::

   **リリース・移行上の注意: スピン軌道モード。** スピン軌道モードでは次のとおりです。

   (1) ``[mode.param] orbital_site``\ は無視されます。異なるサイトの軌道とラベル
       付けされた軌道間の行も含め、すべての R = 0 の行の交換が厳密に
       取り込まれます。\ ``orbital_site``\ とそのような行を併用する入力では、
       SO RPA、SO FLEX、SO hwave_sc の結果が変わります。
   (2) PairHop 以外の係数に虚部があると拒否されます（以前は虚部が黙って畳み込まれて
       いました。複素 Exchange は issue #302 を参照）。
   (3) このバージョンより前に書かれたスピン軌道のアーカイブ（fingerprint version 1
       またはなし）は作り直す必要があります（どのコマンドがどのファイルを書くかは
       :ref:`sc_so_archive_checks`\ を参照）。

   以前の結果を再現するには、該当する行や虚部を取り除くか、非スピン軌道の
   ソルバーを使ってください。

   スピン軌道モードでは\ ``orbital_site``\ の値は読まれず、不正な値も無視されます。
   キーが指定されていると、計算ごとに WARNING が 1 回出ます: ``orbital_site is
   ignored in spin-orbital mode; all R=0 rows are treated exactly (see migration
   note)``

``enable_spin_orbital = true``\ の計算（:ref:`flex_spin_orbital`\ を参照）は、
次元\ :math:`n_d = 2 n_{\rm orb}`\ のスピン軌道インデックス（スピンブロック順
``s * norb + a``\ ）でアーカイブを書き出します。\ ``longitudinal_bond_channels = true``\ の
計算は同じファイルを\ ``producer_stage = "flex_so_bond"``\ 付きで書き出します。その来歴と
chi0q/chiq のチャネル 0 の内容は\ :ref:`flex_so_bond_tutorial`\ （「出力」）にあります。

- ``sigma.npz``\ ・\ ``green.npz``\ ・\ ``chi0q.npz``\ は
  ``index_convention = "spin_block"``\ を持ちます。\ ``sigma``\ と\ ``green``\ の
  形状は\ ``(1, nmat, nvol, nd, nd)``\ で、\ ``sigma.npz``\ は\ ``"split"``\ 形式の
  アーカイブ（``sigma_static``\ 、\ ``sigma_fluct``\ ）です。\ ``green.npz``\ は
  さらに\ ``green_layout = "b_f_k_o_o_v1"``\ （保存された配列のレイアウト）と
  マーカー\ ``spin_orbital = True``\ を持ち、\ ``sigma.npz``\ は
  ``spin_orbital = True``\ を持ちます。
- この計算のすべてのアーカイブ（\ ``chi0q.npz``\ ・\ ``chiq.npz``\ ・\ ``green.npz``\ ・
  ``sigma.npz``\ ）は、\ ``hwave_sc``\ が検査する version 2 の来歴メンバー
  （\ ``fingerprint_version = 2``\ 、バンド・相互作用・Green 関数のダイジェスト、実現した
  状態）を持ちます。\ :ref:`sc_so_archive_checks`\ を参照してください。以前のバージョンの
  アーカイブ（\ ``fingerprint_version``\ がないか version 1）は\ ``hwave_sc``\ が拒否する
  ので、このバージョンの計算で作り直す必要があります。
- 各ファイルの\ ``fp_green``\ は、そのファイルを作った Green 関数のダイジェストです。
  chi0q/chiq では最後の写像の Green 関数、green/sigma では最終（混合後）の Green 関数で、
  一般に両者は異なります。\ ``state_*``\ のメンバーも同じ規則に従い、chi0q/chiq は最後の
  写像の状態点（その\ ``mu``\ と密度）を、green/sigma は最終状態の状態点を記録します。
  ``green.npz``\ は、同じ計算の chi0q/chiq の\ ``fp_green``\ を\ ``fp_green_map``\ としても
  持ち、\ ``hwave_sc``\ はこれで両者が同じ計算のものであることを確かめます。以前の
  バージョンは、chi0q/chiq にも最終の Green 関数のダイジェストと状態を記録し、
  ``fp_green_map``\ を持ちませんでした。
- ``flex_hf_double_counting``\ が\ ``"none"``\ 以外の計算では、これらのアーカイブはどれも、
  :ref:`sigma.npz <flex_sigma_npz>`\ の4つのメンバー\ ``hf_double_counting``\ 、
  ``sigma_hf_dc``\ 、\ ``hf_dc_mu0``\ 、\ ``hf_dc_n0``\ と、方式と行列の SHA-256
  ダイジェスト\ ``fp_hf_dc``\ も持ちます。ボンドのアーカイブ
  （\ :ref:`flex_so_bond_archive`\ ）も同じです。\ ``fp_hf_dc``\ を書き出すのは
  ``enable_spin_orbital = true``\ の計算だけで、それ以外の計算は4つのメンバーを
  ``sigma.npz``\ だけに書き出します。
- 感受率は1つのスピンフルなチャネルで、\ ``chiq.npz``\ に\ ``chiq``\ として書き出されます。
  形状は\ ``(nmat, nvol, nd, nd, nd, nd)``\ で、\ ``chi_convention = "spin_orbital"``\ 、
  ``chi_orbital_layout = "acbd"``\ 、\ ``index_convention = "spin_block"``\ を伴います。
  スピン・電荷の分離がないため、\ ``chiq_s``\ ・\ ``chiq_c``\ は書き出されません。
- ``chi0q.npz``\ と\ ``chiq.npz``\ は真偽値のマーカー\ ``spin_orbital = True``\ も
  持ちます。このキーはスピン軌道の計算だけが書き込みます。\ ``enable_spin_orbital``\ を
  使わない計算のアーカイブはこのキーを持ちません（メンバーは変わりません）。
  スピン軌道モードの\ ``hwave_sc``\ は chi0q アーカイブにこのマーカーを要求します。
- ``energy.dat``\ の\ ``Sx``\ ・\ ``Sy``\ ・\ ``Sz``\ は全スピン軌道密度から計算されます
  （UHFk と同様、\ ``Sx``\ と\ ``Sy``\ はスピン軌道計算でのみ書き出されます）。

``hwave_sc``\ は\ ``chi0q_mode = "flex"``\ でこれらのアーカイブ
（\ ``chiq.npz``\ 、\ ``chi0q.npz``\ 、\ ``green.npz``\ 。FLEX の実行で
``[file.output]``\ の\ ``chiq``\ 、\ ``chi0q``\ 、\ ``green``\ を指定してください。
FLEX は指定されたアーカイブだけを出力します）を読みます。静的なソルバー
（\ :ref:`sc_spin_orbital`\ を参照）でも、すべてのボソン振動数の\ :math:`\chi`\ を使う
動的なソルバー（\ :ref:`sc_spin_orbital_dynamic`\ を参照）でも使えます。
これは\ ``longitudinal_bond_channels``\ を使わない計算についてです。\ ``chi0q_mode =
"flex"``\ では、ボンドチャネル付きのスピン軌道 FLEX の出力は\ ``hwave_sc``\ のオンサイトの
ソルバーが拒否します。
そのような計算をフィリング指定で実行して得た\ ``green.npz``\ は、スピン軌道モードの
``hwave_sc``\ のボンド経路で\ ``bond_green``\ に指定して使います
（\ :ref:`sc_so_bond_green`\ ）。
そのボンドアーカイブは、動的なボンド経路の\ ``chi0q_mode = "flex"``\ の入力です
（\ :ref:`sc_so_bond_dynamic`\ ）。Python のコードからは関数
``load_so_bond_archive``\ で読み、スクリプトでは\ ``numpy.load``\ で
中身を見ます（\ :ref:`flex_so_bond_archive`\ を参照）。

スピン偏極した FLEX（Zeeman 磁場）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

スピン軌道モードの FLEX 計算には Zeeman 磁場\ :math:`h`\ をかけられます。符号の規則は
全体を通して一つです。磁場は上向きスピンの準位を\ :math:`+h`\ 、下向きスピンの準位を
:math:`-h`\ だけずらします（Extern 項の\ :math:`\sigma^z`\ の符号）。以下のどちらの方法でも、
``enable_spin_orbital = true``\ 、Geometry の\ ``norb``\ を\ :math:`2 n_{\rm orb}`\ とし、
Transfer ファイルをインターリーブしたスピン軌道インデックス（1始まりのファイル上の
インデックス\ :math:`2a + s + 1`\ 、物理軌道が\ :math:`a = 0, \ldots, n_{\rm orb} - 1`\ 、
上向きが\ :math:`s = 0`\ 、下向きが\ :math:`s = 1`\ ）で書く必要があります。

- **方法 1: Transfer に Zeeman 項を書く。** 各物理軌道\ :math:`a = 0, \ldots, n_{\rm orb} - 1`\ についてオンサイト項を
  加えます（1始まりのファイル上のインデックス）::

     0 0 0  2a+1 2a+1  +h 0.0     # up:   +h
     0 0 0  2a+2 2a+2  -h 0.0     # down: -h

- **方法 2: Extern + coeff_extern。** Extern ファイルは\ **物理**\ 軌道インデックスを
  使います。各\ :math:`R`\ について\ :math:`n_{\rm orb} \times n_{\rm orb}`\ 行列で、
  インデックスは\ :math:`1, \ldots, n_{\rm orb}`\ 、形式は\ ``enable_spin_orbital``\ を
  使わない場合と同じ Wannier90 形式です。Transfer ファイルのスピン軌道インデックス
  :math:`1, \ldots, 2 n_{\rm orb}`\ は使いません。物理軌道の範囲外のインデックス、
  または別の軌道数を宣言するヘッダ（2行目）は拒否されます。演算子は
  :math:`\sum H_{ab}(R)\,\sigma^z_{ss'}\,c^\dagger_{as} c_{bs'}`\ で、
  ``[mode.param] coeff_extern``\ 倍されます。\ ``coeff_extern``\ の既定値は 0.0 なので、
  Extern ファイルを効かせるには設定してください（例えば 1.0）。\ ``coeff_extern = 1.0``\ で
  :math:`H_{aa}(0) = h`\ （Extern ファイル上のインデックス\ :math:`a + 1`\ ）とすると方法 1 と同じになります。

2軌道、\ :math:`h = 0.1`\ の場合を並べると次のとおりです::

   # Route 1 -- Transfer, spin-orbital indices 1..4       # Route 2 -- Extern, physical indices 1..2; coeff_extern = 1.0
   0 0 0  1 1   0.1 0.0     # orbital 1 up   +h           0 0 0  1 1   0.1 0.0
   0 0 0  2 2  -0.1 0.0     # orbital 1 down -h           0 0 0  2 2   0.1 0.0
   0 0 0  3 3   0.1 0.0     # orbital 2 up   +h           # down gets -h from sigma^z
   0 0 0  4 4  -0.1 0.0     # orbital 2 down -h

どちらか一方の方法だけを使ってください。両方書くと磁場が足し合わされます。
:math:`h > 0`\ では下向きスピンが有利になるので、フィリング一定のもとで\ ``energy.dat``\ の
``Sz``\ は負になります。磁場の値ごとに別の状態点です。磁場を掃引するときは、値ごとに
FLEX を実行し直してください。

``enable_spin_orbital = true``\ では FLEX は Extern による方法を受け付けます
（スピン軌道モードの FLEX には\ ``flex_hartree_fock = true``\ が必要です）。スピン軌道
モードの RPA と\ ``hwave_sc``\ も受け付けます。\ ``enable_spin_orbital``\ を使わない場合、
``flex_hartree_fock = true``\ が外場を受け付けるのは、スピンに依存するスピン分解した
（9列の）\ ``Transfer``\ と一緒に与えたときだけで、スピンフリーの計算では拒否します。
``flex_hf_double_counting``\ を使うと、基準の密度は磁場を含みます。
:ref:`flex_hf_double_counting_tutorial`\ を参照してください。

``enable_spin_orbital``\ を使わない計算の出力ファイルはEliashberg方程式ソルバー
(``hwave_sc``) の入力としても使用できます。詳細は\ :doc:`/rpa/tutorial/sc-index`\ を参照してください。


.. _flex_params:

FLEX固有のパラメータ
----------------------------

FLEXソルバーは\ ``[mode.param]``\ セクションで以下のパラメータを受け付けます:

.. list-table::
   :header-rows: 1
   :widths: 20 10 10 60

   * - パラメータ
     - 型
     - デフォルト
     - 説明
   * - ``IterationMax``
     - int
     - 100
     - SCF反復の最大回数（0以上の整数）。それ以外の値（負の数、\ ``1e3``\ の
       ような浮動小数点数、文字列、真偽値）は拒否されます。\ ``0``\ では反復を
       行いません。
   * - ``Mix``
     - float
     - 0.2
     - 自己エネルギー更新の混合パラメータ\ :math:`\alpha`\ 。
       小さい値はより安定な収束を与えますが、進行が遅くなります。
   * - ``EPS``
     - int/float
     - 6
     - 収束判定基準。整数\ :math:`n`\ の場合、閾値は\ :math:`10^{-n}`\ 。
       1未満の浮動小数点数の場合、直接閾値として使用。
   * - ``mixing_scheme``
     - str
     - "linear"
     - 自己エネルギーの更新方法。``"linear"``\ は従来の線形混合
       :math:`\Sigma \leftarrow (1-\alpha)\Sigma + \alpha\Sigma_{\mathrm{new}}`\ 。
       ``"anderson"``\ は直近の反復・残差履歴に基づく Anderson 加速
       （Pulay/DIIS型の外挿）で、同じ固定点により少ない反復数で到達します
       （例: :math:`U=3.5`, ``Mix=0.2``\ の8×8 Hubbardで78→13反復）。
       履歴が退化した場合は自動的に線形ステップへフォールバックします。
       どちらの方法でも、非因果的で物理的でない解に収束することがあり、その場合は
       WARNING を出力します（\ :ref:`flex_causality`\ を参照）。
   * - ``anderson_depth``
     - int
     - 5
     - Anderson 加速の履歴の深さ\ :math:`m`\ 。メモリは\ :math:`\Sigma`\ サイズの
       配列\ :math:`2m`\ 本分増加します（GPU実行時はデバイス上に保持）。
   * - ``flex_stoner_cap``
     - float
     - (指定なし)
     - 0 より大きく 1 より小さい値。反復の Stoner 因子\ :math:`\lambda`\ が 1 以上の間だけ、
       RPA の梯子に入る相互作用に\ ``flex_stoner_cap``\ :math:`/\lambda`\ を掛けます。
       元の相互作用での反復だけを収束とみなします。最初の反復が RPA の極を超える計算の
       収束を速め、因果的な解に至りやすくします。最初は\ ``0.98``\ を勧めます。
       ``longitudinal_bond_channels``\ とは併用できません。収束しない場合の対処は
       :ref:`Ch:Config_rpa`\ を参照してください。
   * - ``flex_sigma_hermitian_projection``
     - bool
     - true
     - 自己エネルギーを更新するたびに（および\ ``sigma_init``\ の初期値に対して）、
       :math:`\Sigma(\mathbf{k}, i\omega_n) = \Sigma(\mathbf{k}, -i\omega_n)^\dagger`
       を満たす部分へ射影します。すなわち各\ :math:`\mathbf{k}`\ で
       :math:`\Sigma \leftarrow [\Sigma(i\omega_n) + \Sigma(-i\omega_n)^\dagger]/2`\ 。
       この関係はエルミートな問題の自己エネルギーで厳密に成り立ち、FLEX の写像も
       これを保つため、対称な計算は丸め誤差の範囲でしか変わりません。射影がないと、
       裸の Stoner 不安定性を超えたコールドスタートでは丸め誤差程度の非対称成分が
       過渡的な発散とともに増幅されます。計算はゆっくり減衰する残差を残すか、
       対称性の破れた非因果的な解（エルミートな問題の
       自己エネルギーではない）に収束することがあります。そのようなアーカイブは
       ``sigma_init``\ に使う\ ``flex_hartree_fock = true``\ の計算の密度チェックでも
       拒否されます。一様格子と IR ノードの両方、すべてのスキームで適用されます。
       ``false``\ で射影しない従来の更新に戻り、最終的な偏差が\ :math:`10^{-6}`\ を
       超えると終了時に警告します。既存のアーカイブの確認には
       ``hwave_sigma_split --check``\ を使います。
   * - ``matsubara_basis``
     - str
     - "uniform"
     - 松原軸の表現。``"uniform"``\ （デフォルト、従来どおり）または\ ``"ir"``
       （sparse-ir の中間表現基底。χ₀ と Σ をスパースノード上でネイティブに
       計算するため、一様FFT由来の\ :math:`O(\beta/N_{\mathrm{mat}})`
       離散化アーティファクトが原理的に生じません）。``Nmat``\ は出力グリッド
       として従来どおり必要で、出力ファイルは一様グリッドへ密評価されます。
       ``calc_scheme = "reduced"``\ 、``"general"``
       のいずれとも併用でき、ボンドチャネルを使わないスピンフリーの general FLEX では
       ``flex_hartree_fock = true``\ とも併用できます（CPU のみ。
       :ref:`IR 基底上の Hartree-Fock <flex_hf_ir_tutorial>`\ を参照）。オプションの
       `sparse-ir <https://sparse-ir.readthedocs.io>`_\ が必要です。μ探索は
       :math:`n = -\mathrm{Tr}\,G(\tau=\beta^-)`\ の基底評価に置き換わり、
       ``coeff_tail``\ は不要（無視）になります。
   * - ``ir_tol``
     - float
     - 1e-8
     - IR基底の打ち切り精度\ :math:`\varepsilon`\ 。
   * - ``ir_wmax``
     - float
     - auto
     - IR基底の実周波数バンド幅（ハミルトニアンと同じエネルギー単位）。
       省略時はバンド幅と相互作用スケールから自動推定（推定不能なら明示指定を
       求めるエラー）。係数テールの減衰診断が常時走り、帯域不足は警告されます。
       自動推定値は\ ``3*(max|eps - mu| + 相互作用)``\ （化学ポテンシャルを
       基準にしたスペクトル半幅＋最大相互作用スケール）で、動的 Eliashberg
       ソルバと同一です。これにより FLEX から Eliashberg へ渡す際に同じ基底に
       揃います。（以前は\ ``3*(2*max|eps| + 相互作用)``\ で、オンサイトの
       エネルギーオフセットを二重に数えていました。``ir_wmax``\ を明示指定した
       実行は影響を受けません。）
   * - ``sigma_init_on_error``
     - str
     - "warn"
     - IR実行で\ ``sigma_init``\ のフィット残差が\ ``ir_tol``
       の100倍を超えた場合の挙動: ``"warn"``\ は使用して警告、``"abort"``
       はエラー停止、``"zero"``\ はゼロ初期化に退避します。分割した初期値
       （\ ``sigma_convention = "split"``\ ）ではフィットするのは\ ``sigma_fluct``\ だけで、
       ``"zero"``\ はこれをゼロから始め、\ ``sigma_static``\ は保持します。
       ``flex_hartree_fock``\ を使わない IR 計算でも同じです。
   * - ``write_densified``
     - bool
     - true
     - IR実行専用。``true``\ （デフォルト）では全出力ファイルを一様\ ``Nmat``
       グリッドへ密評価して書き出します（従来形式、全ツールで可読）。
       ``false``\ では出力がスパースIRノードのまま保存され、IR実行の残りの
       支配的コストである密評価・書き出しの固定費が消え、ファイルサイズも
       約\ ``Nmat``/L 分の1になります。IR対応の下流（動的 Eliashberg の
       ``[eliashberg] matsubara_basis = "ir"``\ 、および次のIR FLEX実行への
       ``sigma_init``\ 連鎖）は直接読めます。一様グリッド前提のリーダー
       （静的\ ``hwave_sc``\ 、``chi0q_init``\ 、旧解析スクリプト）は明示エラーで
       停止します。下の注意も参照してください。
   * - ``flex_second_order``
     - str
     - "local"
     - ``calc_scheme = "general"``\ のみ。有効相互作用の2次カーネルです。
       ``"local"``\ （デフォルトであり、受け付けられる唯一の値）は受理された
       全ての相互作用項について厳密な局所2次カーネルを構築します。
       ``"takimoto"``\ （2.0.0 のリリース前の開発版の Takimoto-Hotta-Ueda の式）は
       廃止されており、拒否されます。
       :ref:`flex_second_order_tutorial`\ および設定ファイルの説明を
       参照してください。
   * - ``gpu``
     - bool
     - false
     - ``true``\ で SCF ループ（dressed G、chi0q、chiq、V_eff、自己エネルギー）を
       GPU（CuPy）で実行します。CuPy または CUDA デバイスが無い場合は警告を出して
       CPU（numpy）実行へフォールバックします（結果は同一）。化学ポテンシャル探索も
       スピンブロックあたりの成分数が2以下（1軌道、およびスピン縮約した2軌道系など）
       なら閉形式の固有値により GPU 上で実行され、3以上の場合のみ非エルミート
       固有値分解を CPU で実行します。一様グリッドでは、\ ``flex_hartree_fock = true``\ を
       単独で指定した場合はこの通常の GPU 経路が使われます。
       ``longitudinal_bond_channels = true``\ の場合は代わりに、
       :ref:`flex_bond_hf_tutorial`\ で説明するボンド分解した GPU 経路が
       使われます。\ ``matsubara_basis = "ir"``\ では\ ``flex_hartree_fock = true``\ は
       CPU のみで実行され、\ ``gpu = true``\ は拒否されます。
   * - ``fft_workers``
     - int
     - 1
     - 空間 FFT のワーカースレッド数（``scipy.fft``\ による並列化）。デフォルト
       ``1``\ は従来どおりの直列 numpy（並列化はオプトイン）。``-1``\ で全コアを
       使用。GPU 実行時は無視されます。複数の計算を同時に走らせる場合は
       小さめの値に設定してください。1 以外の値では結果が末尾の桁で
       変わることがあります。下の Tips の「多コアの CPU」も参照してください。
   * - ``flex_pair_space``
     - str
     - "auto"
     - ``calc_scheme = "general"``\ のみ。\ ``"auto"``\ （デフォルト）は、軌道が
       複数のサイトをなす場合（\ ``orbital_site``\ 、または\ ``SubShape``\ による
       畳み込み）に、\ ``enable_spin_orbital``\ と\ ``longitudinal_bond_channels``\ が
       なければ同一サイトの軌道ペア上で解きます。結果は全空間の計算と丸め誤差の
       範囲で一致し、\ ``[file.output] chi_full = true``\ でなければ感受率の
       アーカイブはコンパクトなレイアウトで書き出されます。\ ``"full"``\ は全
       :math:`n_\mathrm{orb}^2`\ ペア上で解きます。大文字小文字は区別せず、それ以外の
       値は拒否されます。\ :ref:`flex_pair_space`\ を参照してください。

その他のパラメータ (``T``, ``CellShape``, ``Nmat``, ``filling``\ 等)
はRPAソルバーと共通です。詳細は\ :ref:`Ch:Config_rpa`\ を参照してください。
ボンドのキー（\ ``longitudinal_bond_channels``\ とその関連キー）と、ボンドチャネル付きの
スピン軌道 FLEX のレイアウトを選ぶ\ ``so_bond_layout``\ もそこにあります。スピン軌道モード
（\ ``enable_spin_orbital = true``\ ）での\ ``longitudinal_bond_channels``\ 、
``so_bond_layout``\ 、\ ``longitudinal_bond_memory_cap_gb``\ （未指定は利用可能メモリの
``0.8``\ 倍で、\ ``8.0``\ ではありません）、\ ``longitudinal_bond_freq_batch``\ （未指定は
16、8、4、2、1 のうち上限に収まる最大の値）については\ :ref:`flex_so_bond_tutorial`\ を
参照してください。

.. note::

   **IR基底でFLEXを実行するには。** オプションの依存パッケージを一度
   インストールし（``pip install -U "sparse-ir>=2.1.5" "pylibsparseir>=0.10"``\ ）、既存のFLEX入力の
   ``[mode.param]``\ に1行追加するだけです。``Nmat``\ を含め他の行は
   そのままで動作します:

   .. code-block:: toml

      [mode]
      mode = "FLEX"
      calc_scheme = "reduced"     # または "general"
      [mode.param]
      CellShape = [64, 64, 1]
      SubShape = [1, 1, 1]
      T = 0.05
      Nmat = 4096                 # 従来どおり必要（出力グリッド）
      matsubara_basis = "ir"      # sparse-IR 軸へのオプトイン
      # ir_tol = 1e-8             # 省略可: 基底の打ち切り精度
      # ir_wmax = 30.0            # 省略可: バンド幅（自動推定あり）

   SCF は\ ``Nmat``\ 個の振動数の代わりに数十個のスパースノード上で走り
   （例: :math:`T=0.05`\ で 4096 → 42）、出力ファイルはすべて\ ``Nmat``
   グリッドへ密評価して書き出されるため、下流のツール（動的 Eliashberg
   ソルバーを含む）は無変更で動作します。``coeff_tail``\ はこのパスでは
   無視されます（IR基底が\ :math:`1/(i\omega)`\ テールを厳密に保持するため）。

   **IRネイティブ出力。** さらに\ ``write_densified = false``\ を指定すると
   出力はスパースノードのまま保存されます。IRで完結するチェーン — IR FLEX
   → 動的 Eliashberg（``[eliashberg] matsubara_basis = "ir"``\ ）、あるいは
   温度スイープで次のIR FLEX実行へ\ ``sigma_init``\ で継ぐ場合（異なる温度
   間のseedにも対応）— で使うと、密評価とファイル書き出しの固定費が完全に
   消えます。ネイティブファイルは\ ``.npz``\ 内の
   ``frequency_grid = "sparse_ir_nodes"``\ キーで識別できます。

   ``flex_hartree_fock = true``\ で書き出した\ ``sigma_init``\ （\ ``sigma_convention =
   "split"``\ 、一様グリッドでも IR ノード上でも）は、これを使わない IR 計算の初期値にも
   なります。\ ``sigma_static``\ は厳密に足し戻され、計算のノードへ再フィットされるのは
   ``sigma_fluct``\ だけです（以前のバージョンは一様グリッドの分割アーカイブを定数ごと
   まとめて再フィットしていましたが、定数は IR 基底では表せません）。
   :ref:`IR 基底上の Hartree-Fock <flex_hf_ir_tutorial>`\ を参照してください。

   .. warning::

      振動数軸を位置で参照する旧解析スクリプト（例: ``Nmat/2``\ の静的
      スライス）に\ ``write_densified = false``\ の出力を渡さないでください。
      振動数軸は一様グリッドではなくスパースノードです。H-wave内の
      リーダーはすべて検出して明示エラーで停止しますが、外部スクリプトは
      検出できません。一様グリッドのファイルが必要になった場合は、
      ``write_densified = true``\ でFLEXを再実行するか（ネイティブ出力の
      ``sigma_init``\ でseedすれば安価です）、ドキュメント記載のスニペットで
      オフライン密評価してください（英語版チュートリアル参照）。分割形式の
      ``sigma.npz``\ （\ ``sigma_convention = "split"``\ ）では\ ``sigma_fluct``\ だけを
      フェルミオンの軸（振動数は軸 1）で密評価し、\ ``sigma_static``\ を足し戻してください（定数は IR
      基底の外にあります）。

.. note::

   FLEXソルバーは\ ``calc_scheme``\ として\ ``"reduced"``\ または
   ``"general"``\ を受け付けます。``"reduced"``\ スキームは
   縮約形の感受率を利用し、相互作用の密度-密度成分で解きます。
   ``Exchange``/``PairHop``\ は密度-密度頂点を持たないため **拒否** されます
   （受理すると無音で効果ゼロになるため）。
   ``"general"``\ スキームは常磁性の完全頂点（full-vertex）パスであり、
   完全なKanamori頂点（MYOの式。:ref:`上記 <flex_scope>`\ を参照）を保持
   します。ただし **spin-freeモード専用** であり、
   ``spin_mode = "spin-diag"``\ や\ ``"spinful"``\ に対しては\ ``ValueError``\ を
   送出します。唯一の例外は\ ``enable_spin_orbital = true``\ と
   ``flex_hartree_fock = true``\ の併用で、\ :ref:`flex_spin_orbital`\ の
   スピン軌道 FLEX（オンサイトおよびセル内の相互作用。オフサイトの行は
   ``longitudinal_bond_channels = true``\ で受け付けます。\ :ref:`flex_so_bond_tutorial`\ を
   参照）になります。\ ``flex_hartree_fock``\ が
   なければ一般スキームは\ ``enable_spin_orbital``\ を拒否し、reduced スキームは常に
   拒否します。スピンフリーの一般パス（\ ``enable_spin_orbital``\ なし）でボンド
   チャネルを使わない場合、オフサイト項は
   ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ について受理されます
   （同一軌道・軌道間のいずれも、副格子折り畳みの有無を問わず）。いずれも
   **ring の頂点には** Hartree（密度）部分 :math:`V(q)`\ としてのみ入り、
   オフサイト項の交換
   （Fock）交差は :math:`q`\ のみの頂点では表現できないため含まれません
   （RPA ring と同じ近似で、ソルバーはその旨の警告をログに出します）。
   ただし **2次** については、デフォルトの
   ``flex_second_order = "local"``\ がこれらの項の直接スケルトンと
   全てのオンサイト・オフサイト混合図を厳密に含みます。そこで欠けるのは
   2つのオフサイト頂点の交換スケルトンだけです
   （:ref:`flex_second_order_tutorial`\ を参照）。
   これらのクラスはいずれも RPA ring と要素完全一致が実測されています
   （省かれた交換交差は、RPA ソルバーの実験的なボンド分解縦方向チャネル
   ``longitudinal_bond_channels = true``\ で静的に取り込めます。
   :ref:`rpa_longitudinal_bond`\ を参照。Hartree-Fock FLEX では自己無撞着に
   取り込まれます。:ref:`flex_bond_hf_tutorial`\ を参照）。
   ボンド分解チャネルを使わない場合、オフサイトの\ ``Exchange``\ と
   ``PairHop``\ は\ ``ValueError``\ となります。オフサイトの\ ``Exchange``\ には、
   :math:`q`\ に依存する
   スピン・電荷頂点で表せる効果がありません（厳密対角化で確認済み）。
   その物理はスピン反転（transverse）型で、この spin-free 経路では計算されず、
   わずかに残る部分は bond 分解した頂点を必要とします。オフサイトの
   ``PairHop``\ は局所対の形が存在しません。これらの実係数のオフサイト項を
   spin-free FLEX に取り込むには、\ ``flex_hartree_fock = true``\ と
   ``longitudinal_bond_channels = true``\ の両方を設定してください。
   ボンド頂点にはオフサイトの\ ``PairHop``\ も含まれるため、該当する行を
   破棄するという RPA の警告は出ません。
   オンサイトの\ ``Exchange``
   と\ ``PairHop``\ の非対角頂点は **保持されます**\ （本スキームの目的）が、
   ``PairLift``\ は粒子-正孔頂点に\ ``S=C=0``\ で寄与せず **無効（inert）** で、
   厳密にゼロである旨の表示とともに受理されます。general パスは\ ``chiq_s``/``chiq_c``\ をMYO規約で
   保存し（``chi_convention="myo"``\ タグ付き）、``hwave_sc``\ が自動的に読み取り
   ます。いずれのスキームでも
   ``calc_type = "ring+ladder"``\ には対応していません（ソルバーは
   ``ValueError``\ を送出します）。

   .. _flex_general_transpose_fix_ja:

   .. warning::

      ``calc_scheme = "general"``\ **の結果が変わります。** 本修正まで
      general パスは、有効相互作用を構築する際に軌道ペア添字の余分な転置を
      行っていました。このため自己エネルギーが転置されたバブルから構成され、
      ``sigma.npz``\ および そこから導かれる量（占有数、エネルギー、
      Eliashberg固有値）は軌道対角成分は正しく、**軌道非対角成分が誤って
      いました**。本スキームは開発版にしか存在したことがないため、影響を
      受けるのは\ ``develop``\ 上での作業であり、リリース版ではありません。
      1軌道の計算は影響を受けません（転置が恒等写像になるため）。多軌道の
      計算は、Green関数が軌道非対角の重みを持つ場合に影響を受けます。密度成分のみの相互作用（``CoulombIntra``\ のみ）では、general と
      reduced スキームの自己エネルギーが本来あるべき通り機械精度で一致する
      ようになりました。

      保存される感受率は **変わりません**。``chi0q.npz``\ は出力時点で既に
      転置し戻されており、``chiq_s``/``chiq_c``\ も別途修正済みです
      （``chi_orbital_layout``\ マーカーと\ ``[a,c,b,d]``\ 順での書き出し）。
      転置を発生源で取り除くことは、それら出力側の補正の結果を変えるのでは
      なく、補正自体を不要にします。2軌道Kanamori模型で実測すると、保存
      される\ ``chi0q``\ はビット単位で一致し、``chiq_s``/``chiq_c``\ は相対
      10⁻¹⁴ で一致します（残差は行列積とチャネル線形解の浮動小数点誤差）。
      この等価性が厳密な代数として成り立つのは、スピン/電荷相互作用行列が
      軌道ペア転置について対称である間に限られます。これはオンサイト相互
      作用パラメータが軌道添字について対称であれば成り立ち、物理的な場合が
      これに当たります。なおH-waveは現在この対称性を検査していません。

      **再生成が必要なもの。** 本修正以前の多軌道\ ``calc_scheme = "general"``
      計算の\ ``sigma.npz``\ と\ ``green.npz``\ 、およびそこから導かれた量です。
      ``chi0q``/``chiq_s``/``chiq_c``\ は本件を理由とする再生成は不要です。
      1軌道の計算は影響を受けず、``calc_scheme = "reduced"``
      も影響を受けません。

   ``"general"``\ **+ IR のメモリ使用量。** ``matsubara_basis = "ir"``\ （上記）
   は\ ``calc_scheme = "general"``\ でも利用できますが、IRが圧縮するのは
   *振動数* 軸のみで（``Nmat``/L 倍、目安20〜40倍）、:math:`N_{\mathrm{orb}}`
   に対するスケーリングは変わりません。``"general"``\ は完全なrank-4軌道頂点を
   保持するため、chi0q/chiq/sigma のストレージはもともと
   :math:`O(N_{\mathrm{orb}}^4)`\ でスケールし（軌道方向の縮約はさらに悪化
   します）、``"general"`` + IR は到達可能な\ ``Nmat``/:math:`\beta`\ を拡張
   しますが、到達可能な\ :math:`N_{\mathrm{orb}}`\ は拡張しません。多軌道系の
   ``"general"``\ 実行ではメモリに注意してください（FLEXのGPU経路のVRAM
   プリフライトは、実行のメモリ余裕が乏しい場合すでに警告を出します）。


サンプル 3: 鉄系超伝導体2軌道モデル
-----------------------------------------

モデル
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

3番目のサンプルは、Raghu et al. [5]_ が提案した
**鉄系超伝導体の2軌道最小モデル** です。
Fe-As面を正方格子（1-Fe単位胞）上の\ :math:`d_{xz}`\ と
:math:`d_{yz}`\ 軌道で記述します。

.. math::

   H_0(\mathbf{k}) = \begin{pmatrix}
   \varepsilon_x(\mathbf{k}) & \varepsilon_{xy}(\mathbf{k}) \\
   \varepsilon_{xy}(\mathbf{k}) & \varepsilon_y(\mathbf{k})
   \end{pmatrix}

ここで

.. math::

   \varepsilon_x(\mathbf{k}) &= -2t_1 \cos k_x - 2t_2 \cos k_y - 4t_3 \cos k_x \cos k_y \\
   \varepsilon_y(\mathbf{k}) &= -2t_2 \cos k_x - 2t_1 \cos k_y - 4t_3 \cos k_x \cos k_y \\
   \varepsilon_{xy}(\mathbf{k}) &= -4t_4 \sin k_x \sin k_y

パラメータ: :math:`t_1 = -1.0`, :math:`t_2 = 1.3`,
:math:`t_3 = t_4 = -0.85`\ 。

相互作用はKanamoriパラメータ化に従います:

.. math::

   H_{\mathrm{int}} = U \sum_{i,\alpha} n_{i\alpha\uparrow} n_{i\alpha\downarrow}
   + U' \sum_{i,\alpha<\beta} n_{i\alpha} n_{i\beta}
   - J \sum_{i,\alpha<\beta,\sigma} n_{i\alpha\sigma} n_{i\beta\sigma}
   - J \sum_{i,\alpha<\beta} \left( S^+_{i\alpha} S^-_{i\beta} + \mathrm{h.c.} \right)

:math:`U = 1.5`, :math:`J = 0.25`, :math:`U' = U - 2J = 1.0`,
温度\ :math:`T = 0.1`\ 、ハーフフィリング (:math:`n = 2`)。
各項は順に\ ``CoulombIntra``\ 、\ ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Exchange``
に対応します。ファイルには\ :math:`(\alpha, \beta)`\ と\ :math:`(\beta, \alpha)`
の両方の行を書きますが、軌道の組は1回だけ数えます
（\ :doc:`/rpa/filespecification/inputfiles/interaction`\ を参照してください）。
後ろの3項の和は
:math:`(U' - J/2) \sum_{i,\alpha<\beta} n_{i\alpha} n_{i\beta} - 2J \sum_{i,\alpha<\beta} \mathbf{S}_{i\alpha}
\cdot \mathbf{S}_{i\beta}`\ に等しくなります。完全なKanamori相互作用に現れる
ペアホッピング\ :math:`J' \sum_{i,\alpha\neq\beta} c^\dagger_{i\alpha\uparrow}
c^\dagger_{i\alpha\downarrow} c_{i\beta\downarrow} c_{i\beta\uparrow}`\ は、
このサンプルには\ **含まれません**\ 。含める場合は\ ``PairHop``\ ファイルを追加してください。

フェルミ面は\ :math:`\Gamma`\ 点のホールポケットと
:math:`M = (\pi, 0)` / :math:`(0, \pi)`\ の電子ポケットから成ります。
これらのポケット間のネスティングが
:math:`\mathbf{Q} = (\pi, 0)`\ における強いスピンゆらぎを駆動します。
これが鉄系超伝導体の特徴的な物理です。

.. [5] S. Raghu, X.-L. Qi, C.-X. Liu, D. J. Scalapino, and S.-C. Zhang,
   Phys. Rev. B **77**, 220503(R) (2008).

入力ファイルの準備
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

サンプルファイルは\ ``docs/ja/source/flex/sample/iron_2orb/``\ にあります。

**パラメータファイル** (``input.toml``):

.. literalinclude:: ../sample/iron_2orb/input.toml

**格子情報** (``geom.dat``):

.. literalinclude:: ../sample/iron_2orb/geom.dat

同一サイトに2つの軌道 (:math:`d_{xz}`\ と\ :math:`d_{yz}`)。

**トランスファー積分** (``transfer.dat``):

.. literalinclude:: ../sample/iron_2orb/transfer.dat

特徴的な2ポケットフェルミ面を生成するホッピングパラメータ。

**相互作用**:

.. literalinclude:: ../sample/iron_2orb/coulombintra.dat

.. literalinclude:: ../sample/iron_2orb/coulombinter.dat

.. literalinclude:: ../sample/iron_2orb/hund.dat

.. literalinclude:: ../sample/iron_2orb/exchange.dat


計算の実行
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

    $ cd docs/ja/source/flex/sample/iron_2orb
    $ hwave input.toml

.. code-block:: text

    FLEX iteration 1/200
    FLEX._find_mu_dressed: mu = 1.562757
      convergence: |dSigma|/|Sigma| = 1.000e+00
    FLEX iteration 2/200
    FLEX._find_mu_dressed: mu = 1.553287
      convergence: |dSigma|/|Sigma| = 7.989e-01
    ...
    FLEX iteration 62/200
    FLEX._find_mu_dressed: mu = 1.519494
      convergence: |dSigma|/|Sigma| = 9.156e-07
    FLEX converged after 62 iterations


計算結果
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**スピン・電荷感受率**:

.. figure:: ../sample/iron_2orb/chi_spin_charge.png
   :width: 90%
   :align: center

   静的スピン感受率\ :math:`\chi_s(\mathbf{q})`\ （左）と電荷感受率
   :math:`\chi_c(\mathbf{q})`\ （右）。
   スピン感受率は\ :math:`\mathbf{Q} = (\pi, 0)`\ および\ :math:`(0, \pi)`\ に
   ピークを持ち、ホールポケットと電子ポケット間のネスティングを反映しています。
   これは単一バンドHubbardモデル（\ :math:`(\pi, \pi)`\ にピーク）とは
   定性的に異なります。

**軌道分解自己エネルギー**:

.. figure:: ../sample/iron_2orb/sigma_orbital.png
   :width: 90%
   :align: center

   最低松原周波数での軌道分解自己エネルギー虚部。
   :math:`d_{xz}`\ 軌道は\ :math:`k_y`\ 方向でより強い散乱を示し、
   :math:`d_{yz}`\ 軌道は\ :math:`k_x`\ 方向で強い散乱を示します。
   この軌道異方性はフェルミ面の軌道構造に起因します。

**自己エネルギーの周波数依存性**:

.. figure:: ../sample/iron_2orb/sigma_matsubara_orbital.png
   :width: 90%
   :align: center

   高対称k点での軌道分解自己エネルギーの周波数依存性。
   :math:`M = (\pi, 0)`\ において\ :math:`d_{yz}`\ 軌道は
   :math:`d_{xz}`\ よりも強くダンピングされ、
   軌道選択的な相関を反映しています。

**プロットスクリプト**:

.. code-block:: bash

    $ python plot_results.py


サンプル 3b: 完全頂点（general）版
-----------------------------------------

上記の鉄系超伝導体モデルは、``calc_scheme = "general"``\ を明示的に選択した
完全頂点（full-vertex）版としても提供されています。相互作用に\ ``Exchange``
が含まれるため、サンプル 3 の\ ``calc_scheme = "auto"``\ も現在は自動的に
**同じ** general スキームに解決されます — 両サンプルは同一の完全頂点
パスを実行し、この版は選択を明示している点だけが異なります。**同一** の
モデルと相互作用ファイル（``CoulombIntra``, ``CoulombInter``, ``Hund``,
``Exchange``\ ）を用い、off-diagonalな完全なKanamori頂点
（スピンフリップのHund結合およびペアホッピング／交換項）を保持します。
これは常磁性の完全頂点MYO定式化 [3]_
（THU [4]_ により裏付けられる）です。

この版は、Hund／交換／ペアホッピングのoff-diagonal頂点が重要となる
多軌道モデル（ここでの鉄系超伝導体モデルなど）で、かつ常磁性のFLEXで
十分な場合に適しています。なお\ ``"general"``\ スキームは
**spin-freeモード専用** であり（``spin_mode = "spin-diag"``/``"spinful"``
に対しては\ ``ValueError``\ を送出し、``enable_spin_orbital``\ には
``flex_hartree_fock = true``\ との併用時のみ対応します。\ :ref:`flex_spin_orbital`\ を参照）、
``calc_type = "ring+ladder"``\ にも対応していません。

サンプルファイルは
``docs/ja/source/flex/sample/iron_2orb_general/``\ にあります。

**パラメータファイル** (``input.toml``):

.. literalinclude:: ../sample/iron_2orb_general/input.toml

サンプル 3 との違いは\ ``[mode]``\ セクションで\ ``calc_scheme = "general"``
を明示している点のみです（サンプル 3 の\ ``"auto"``\ は同じスキームに解決
されます）。格子情報・トランスファー・相互作用ファイルは同一で、結果も
一致します。


.. _flex_pair_space:

同一サイトのペア空間（複数サイトの general FLEX）
------------------------------------------------------

``calc_scheme = "general"``\ の FLEX は、軌道ペア\ :math:`(a, b)`\ 全
:math:`n_\mathrm{orb}^2`\ 個からなる粒子–正孔空間で計算します。裸および dressed
な感受率、RPA の求解、有効相互作用\ :math:`V_\mathrm{eff}`\ とその実空間表現は、
いずれもこのペアを添字とする行列です。軌道が複数のサイトに属する場合、
（ボンドチャネルなしの）general 経路の相互作用は、2つの軌道が同じサイトにある
ペアにしか作用しません。オンサイトの行はそのようなペアを結合し、サイト間の行は
密度部分を通じてペア\ :math:`(a, a)`\ に作用しますが、これも同一サイトのペアです。
したがって自己無撞着計算は同一サイトのペアの集合\ :math:`P`\ の上で閉じ、FLEX は
デフォルトで\ :math:`P`\ 上で解きます。

.. warning::

   **移行上の注意: 複数サイトおよび畳み込みの general FLEX の計算は、デフォルトで
   4軸のコンパクトなアーカイブを書き出すようになりました。** そのような計算の
   ``chi0q.npz``\ 、\ ``chiq_s.npz``\ 、\ ``chiq_c.npz``\ 、\ ``chiq.npz``\ は、6軸の
   ``(nmat, nvol, norb, norb, norb, norb)``\ ではなく、同一サイトのペアのブロック
   ``(nmat, nvol, |P|, |P|)``\ を持ちます。general と reduced のレイアウトを
   ``ndim == 6``\ で見分けるスクリプトは、このファイルでも\ **失敗しません**\ 。
   コンパクトと reduced のレイアウトはどちらも4軸なので、誤った要素を黙って足し合わせ
   ます。代わりに\ ``chi_orbital_layout == "pairs"``\ を調べてください。対処法:

   - ``[file.output] chi_full = true``\ とすれば6軸のファイルを書き出し続けます。
     FLEX の反復計算とその結果（自己エネルギー、グリーン関数、画面に出力される
     すべての結果）は同じです。書き出しのために全空間の感受率を再構成するので、
     全空間の\ :math:`\chi_0`\ 1回分の計算と全サイズのメモリを要します。また、これらの
     ファイルを読む動的な\ ``hwave_sc``\ の計算には、全レイアウト分のメモリが必要になります
     （\ :ref:`sc_pair_space_archives`\ ）。
   - またはサンプルスクリプト ``plot_results.py`` と同様に
     ``hwave.results.read_spin_charge`` で読みます。どのレイアウトも扱えます。
   - アーカイブを直接扱う場合は、下のように ``pair_index`` を使って密度ブロック
     :math:`\chi_{(a,a),(b,b)}` を取り出します。

   .. code-block:: python

      import numpy as np

      with np.load("output/chiq_s.npz") as z:
          chi = z["chiq_s"]
          if "chi_orbital_layout" in z.files and str(z["chi_orbital_layout"]) == "pairs":
              # compact: rows and columns are the orbital pairs of pair_index
              pairs = z["pair_index"]
              dens = np.flatnonzero(pairs[:, 0] == pairs[:, 1])  # the pairs (a, a), a ascending
              x = chi[:, :, dens[:, None], dens[None, :]]
          elif chi.ndim == 6:
              # full general layout [l, q, a, a', b, b']
              a = np.arange(chi.shape[-1])
              x = chi[:, :, a[:, None], a[:, None], a[None, :], a[None, :]]
          else:
              # reduced layout (nmat, nvol, 2*norb, 2*norb): spin-inflated,
              # block-diagonal in spin with axes s*norb + a; take one spin block
              norb = chi.shape[-1] // 2
              x = chi[:, :, :norb, :norb]
      # x[l, q, a, b] = chi_{(a,a),(b,b)}; the orbital sum is x.sum(axis=(-2, -1))

   畳み込んだ計算を\ ``hwave_sc``\ で読む場合、\ ``orbital_site``\ なしの全
   レイアウトのアーカイブはコンパクトなものとは異なる扱いになります。
   :ref:`sc_pair_space_archives`\ の注を参照してください。

**適用条件。** 入力を変えなくても、次の場合にこの制限が使われます。

- ``mode = "FLEX"``\ が general スキーム（\ ``calc_scheme = "general"``\ 、
  または\ ``"general"``\ に解決された\ ``"auto"``\ ）で、\ ``enable_spin_orbital``\ も
  ``longitudinal_bond_channels``\ も指定しない場合で、かつ
- :math:`P`\ が全ペアの集合より小さい場合。これは\ ``[mode.param] orbital_site``\ が
  複数のサイトを宣言する場合、または\ ``SubShape``\ で単位胞を畳み込む場合です。
  畳み込みでは各軌道のコピーがそれぞれ独立したサイトになります（コピー番号と
  ``orbital_site``\ のラベルの組。キーがなければコピーごとに1サイト）。

CPU と GPU の経路、一様な松原グリッドと IR 基底、\ ``flex_hartree_fock = true``\ の
いずれにも対応します。このときログに INFO 行
``general FLEX: pair space restricted to n of N pairs (same-site)``\ が1行出ます。
安全策として、ソルバーはスピンと電荷の相互作用行列および2次の因子が
:math:`P \times P`\ の内側にあることを確認します。\ :math:`P`\ の外のペアに及ぶ要素が
あれば、全ペアで解き、WARNING（\ ``general FLEX: the interaction reaches pairs outside
the same-site set ...``\ ）を出します。項が落とされることはありません。
``[mode.param] flex_pair_space = "full"``\ で制限を無効にできます（\ :ref:`flex_params`\ を
参照）。

結果は全空間で解いた場合と丸め誤差の範囲で一致します。自己エネルギー、グリーン関数、
:math:`\mu`\ 、占有数、エネルギー、\ :math:`P`\ 上の感受率、静的 RPA 極の指標
（\ :ref:`オンサイトの極のチェック <flex_onsite_rpa_pole>`\ を参照。全空間のスペクトルは\ :math:`P`\ 上の
スペクトルに厳密なゼロを加えたものなので、報告される指標は同じです）がそうです。

**削減量。** ペアを添字とする配列はおよそ\ :math:`(|P|/n_\mathrm{orb}^2)^2`\ 倍、
RPA の求解はおよそ\ :math:`(|P|/n_\mathrm{orb}^2)^3`\ 倍に小さくなります。2軌道の
サイトが2つあれば同一サイトのペアは16個中8個、5軌道のサイトが2つあれば100個中50個
です。1台のワークステーション（CPU、numpy）で、単位胞あたり2サイト×2軌道
（\ ``orbital_site = [0, 0, 1, 1]``\ 、\ ``CellShape = [16, 16, 1]``\ ）について
測定した、\ ``chi0q``\ 、\ ``chiq_s``\ 、\ ``chiq_c``\ を書き出す4反復の計算の
Python メモリのピーク（\ ``tracemalloc``\ ）と1反復あたりの時間です。

.. list-table::
   :header-rows: 1
   :widths: 40 15 20 20

   * - 設定
     - ``Nmat``
     - メモリのピーク (MiB)
     - 1反復の時間 (s)
   * - デフォルト（コンパクトなアーカイブ）
     - 128
     - 404
     - 0.43
   * - ``chi_full = true``
     - 128
     - 877
     - 0.43
   * - ``flex_pair_space = "full"``
     - 128
     - 1257
     - 0.88
   * - デフォルト（コンパクトなアーカイブ）
     - 256
     - 749
     - 0.88
   * - ``chi_full = true``
     - 256
     - 1693
     - 0.87
   * - ``flex_pair_space = "full"``
     - 256
     - 2449
     - 1.78

畳み込んだモデル（2軌道の1サイト、\ ``SubShape = [2, 1, 1]``\ 。畳み込み後は4軌道で
同一サイトのペアは8個）でもメモリは同じ値で、\ ``Nmat = 256``\ での1反復は 0.98 s
（全空間では 1.93 s）でした。\ ``chi_full = true``\ では反復のコストはデフォルトと
同じで、計算の最後に全空間のバブル1回分（\ ``Nmat = 256``\ で約 1.1 s）と全サイズの
配列のメモリが加わります。

**コンパクトなアーカイブ。** 制限して解いた計算は、\ ``chi0q.npz``\ 、
``chiq_s.npz``\ 、\ ``chiq_c.npz``\ と結合した\ ``chiq.npz``\ をコンパクトな
レイアウトで書き出します。配列は\ ``(nmat, nvol, norb, norb, norb, norb)``\ ではなく
:math:`P \times P`\ ブロック、形状\ ``(nmat, nvol, |P|, |P|)``\ を持ちます。要素
``[l, q, i, j]``\ は全レイアウトの要素\ ``[l, q, a, a', b, b']``\ で、
``(a, a') = pair_index[i]``\ 、\ ``(b, b') = pair_index[j]``\ です。アーカイブ自身が
``chi_orbital_layout = "pairs"``\ 、\ ``pair_index``\ 、\ ``pair_site_labels``\ 、
``norb``\ 、\ ``pair_space_version``\ でそれを示します（\ :ref:`rpa_chiq_pair_space`\ を
参照）。その他のメンバーは変わりません。\ :math:`P \times P`\ の外の成分はゼロでは
なく、計算されていないだけです。全レイアウトを得るためにブロックをゼロで埋めないで
ください。

**全レイアウトの出力。** ``[file.output] chi_full = true``\ とすると、最後の反復の
後に全空間の感受率を再構成し、従来どおり全レイアウトでアーカイブを書き出します。
再構成は厳密です。最終的なグリーン関数から全空間の\ :math:`\chi_0`\ を1回計算し、
dressed な感受率は\ :math:`P`\ 上の解から

.. math::

   \chi_{P,:} = [1 + \chi_{0,PP} H_{PP}]^{-1}\chi_{0,P,:},\qquad
   \chi = \chi_0 - \chi_{0,:,P} H_{PP}\,\chi_{P,:}

で求めます。スピンチャネルでは\ :math:`H = -U^s`\ 、電荷チャネルでは
:math:`H = +U^c`\ です。\ :math:`P \times P`\ ブロックは制限した計算のものと同じです。
コストは計算の最後の全空間のバブル1回分と全サイズのメモリです（上の表）。
``hwave``\ はこのキーを求解の前に読みます。値は真偽値でなければなりません。
温度スイープ（\ ``hwave_tsweep``\ ）ではすべての段で\ ``chi_full``\ を同じにし、
以前の版で始めたスイープを再開する前には、後段のスクリプトがすべての段で6軸の
ファイルを前提とするなら\ ``chi_full = true``\ としてください（\ :ref:`sc_tsweep`\ を
参照）。

**コンパクトなアーカイブの読み込み。**

- ``hwave_sc``\ は静的（\ ``chi0q_mode = "flex"``\ と\ ``"load"``\ ）および動的
  （一様グリッドと IR ネイティブ）ソルバーでこれを読み、相互作用の局所性の分割に
  アーカイブのサイトラベルを使います。\ :ref:`sc_pair_space_archives`\ を参照して
  ください。畳み込んだ計算のアーカイブについての動作の変更もそこに記しています。
- ``hwave.results``\ は格納されたブロックを返し、\ ``meta``\ に\ ``pair_index``\ と
  ``pair_site_labels``\ を入れます。\ ``read_spin_charge``\ 、\ ``chi_peak``\ 、
  スキャンは全レイアウトと同様に動作します。\ ``chi0q``\ と\ ``chiq``\ の生の
  エクスポートと\ ``density_block``\ には全レイアウトが必要です
  （\ :doc:`/howtouse/ho-index`\ の読み込みの項を参照）。
- RPA ソルバーはコンパクトな\ ``chi0q``\ を\ ``chi0q_init``\ として受け付けません。
  ``chi_full = true``\ で書き出してください。
- 以前の H-wave は、ブロックを誤読せず、未知のレイアウトまたは配列の形状で停止します。

``hwave.solver.flex.FLEX``\ ソルバーを Python スクリプトから直接使う場合は、
``chi_full``\ を\ ``solve()``\ の\ **前に**\ 知らせる必要があります。
``solver.check_output_paths(info_outputfile)``\ を呼ぶ（\ ``hwave``\ と同じく
``[file.output]``\ を読みます）か、\ ``solve()``\ の前に\ ``solver.chi_full = True``\ と
してください。\ ``save_results``\ の時点で設定しても WARNING とともに無視され、
コンパクトなレイアウトが書き出されます。属性
``chi_pair_space``\ がメモリ上の結果のレイアウトを示します。\ ``None``\ なら全
レイアウト、それ以外ならコンパクトなブロックのペア空間です。


.. _flex_tips:

Tips
----------------------------

- **収束しない場合**: SCFループが収束しない場合は、``Mix``\ を小さくする
  (例: 0.1 や 0.05)か、温度を上げてみてください。磁気不安定性に近い
  強相関領域では収束が困難になることがあります。

- **松原周波数**: 正確な結果を得るには十分な数の松原周波数 (``Nmat``)
  が必要です。目安として\ :math:`N_{\mathrm{mat}} \geq 10 / T`\ で
  低周波構造を捉えられます。

- **k点メッシュ**: メッシュサイズ (``CellShape``) は感受率と自己エネルギーの
  運動量構造を分解するのに十分大きくする必要があります。2D系では
  8x8で定性的な結果が得られ、定量的な計算には32x32以上が推奨されます。

- **計算コスト**: FLEXはSCFループのためRPAよりも計算コストが高くなります。
  コストは\ :math:`O(N_{\mathrm{iter}} \times N_k \times N_\omega \times N_d^3)`
  (ここで\ :math:`N_d = N_{\mathrm{orb}} \times N_{\mathrm{spin}}`)
  でスケールします。

- **多コアの CPU**: CPU での実行が使うコア数は二つの設定で決まります。
  ``[mode.param]``\ の\ ``fft_workers``\ （デフォルト 1 は直列の FFT で、
  以前の版との結果のビット単位の一致のためのもの）は空間 FFT のスレッド数で、
  大きな計算ではジョブに割り当てたコア数を指定してください。環境変数
  ``HWAVE_RPA_THREADS``\ はスピン・電荷チャネルの RPA 求解、松原振動数と虚時間の間の
  変換、general の経路の有効相互作用と固有値の計算のスレッド数です
  （デフォルトはコア数、ただし最大 4。OpenBLAS のスレッド上限より下に
  抑えられ、問題が大きいときだけ使われます）。通常は未設定のままで十分です。
  これらの一部はメモリ帯域で律速され、測定では効果の大部分が 4 スレッドで
  得られました。結果はこの設定によりません
  （macOS で numpy 2 より前の版を使う場合は、丸め誤差の程度で変わることがあります）。\ ``OMP_NUM_THREADS``\ と\ ``OPENBLAS_NUM_THREADS``\ は
  この二つのどちらも決めません。H-wave は小さな行列をまとめて解く部分で
  BLAS を 1 スレッドに固定するので、自分で\ ``OPENBLAS_NUM_THREADS=1``\ を
  設定する必要はありません。FLEX は CPU での実行開始時に設定をログに出します
  （\ ``CPU threads: fft_workers = ..., RPA solve pool: up to ... workers``\ ）。
  詳しくは\ :ref:`Ch:Config_rpa`\ の\ ``fft_workers``\ を参照してください。

- **Eliashberg方程式との連携**: FLEX出力ファイル (``chiq_s.npz``,
  ``chiq_c.npz``) は\ ``hwave_sc``\ の\ ``[eliashberg]``\ セクションで
  ``chi0q_mode = "flex"``\ と設定することで使用できます。
  これによりFLEXレベルのスピン・電荷ゆらぎを用いた超伝導不安定性の
  解析が可能になります。

  .. note::

     ``reduced``\ 経路では密度‐密度感受率
     :math:`\chi_{(a,a),(b,b)}`\ しか保存されないため、pairing vertex が
     完全に FLEX で dress されるのは\ ``CoulombIntra``\ のみのモデル
     （または\ ``norb = 1``\ ）に\ **限られます**\ 。``CoulombInter``\ 、
     ``Hund``\ 、``Ising``\ がある場合は非密度チャネルが
     裸のまま入り、ソルバーが警告を出します。``Exchange``\ と\ ``PairHop``\ は
     密度対角の頂点内容を一切持たないため、reduced な感受率とは組み合わせ
     られず\ **拒否されます**\ （FLEX/RPA 段のスキームポリシーとも整合）。
     完全な頂点を得るには
     ``calc_scheme = "general"``\ を使用してください。
     :ref:`Eliashberg の対応する相互作用に関する注意 <sc_supported_inter>`
     も参照してください。

  .. note::

     ``frequency = "static"``\ （デフォルト）では、\ ``chi0q_mode = "flex"``\ を
     ``[eliashberg] bond_channels = true``\ と併用すると **エラーになります**。
     静的なボンド分解パスは Green 関数から
     直接自前の\ :math:`\bar\chi`\ バブルを構成するため、``chi0q``/``chiq``
     ファイルを読み込みません。FLEX でdressされた Green 関数をボンドパスへ
     渡す場合は、FLEX を収束まで実行し、その\ ``green.npz``\ 出力を
     ``[eliashberg] bond_green``\ に指定してください。詳細は
     :ref:`sc_bond_channels_static`\ を参照してください。スピン軌道モードでは、
     ``longitudinal_bond_channels = true``\ のスピン軌道 FLEX をフィリング指定で
     実行した\ ``green.npz``\ を使います。\ :ref:`sc_so_bond_green`\ を参照してください。
     ``frequency = "dynamic"``\ では、\ ``chi0q_mode = "flex"``\ は FLEX が
     ``longitudinal_bond_output_full = true``\ で書き出したボンドアーカイブを読みます。
     :ref:`flex_bond_pairing_tutorial`\ と、スピン軌道モードについては
     :ref:`sc_so_bond_dynamic`\ を参照してください。


実装の詳細と制限事項
----------------------------

対応する相互作用型
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FLEXソルバーは以下の相互作用型に対応しています:

.. list-table::
   :header-rows: 1
   :widths: 25 15 60

   * - 相互作用型
     - 対応
     - 備考
   * - ``CoulombIntra``
     - 対応
     - 軌道内クーロン斥力\ :math:`U`
   * - ``CoulombInter``
     - 対応
     - 軌道間クーロン斥力\ :math:`V`
   * - ``Hund``
     - 対応
     - フント結合\ :math:`J`
   * - ``Exchange``
     - general のみ
     - 交換相互作用\ :math:`J'`\ （密度-密度頂点を持たないため
       ``reduced``\ では拒否。``auto``\ は\ ``general``
       を選択）
   * - ``Ising``
     - 対応
     - イジング型相互作用
   * - ``PairLift``
     - 無効（inert）
     - ペアリフト相互作用 （粒子-正孔頂点は厳密にゼロ。
       全スキームで受理され、感受率チャネルに影響しません）
   * - ``PairHop``
     - general のみ
     - ペアホッピング相互作用 （密度-密度頂点を持たないため
       ``reduced``\ では拒否。``auto``\ は\ ``general``
       を選択）
   * - ``InterAll``
     - **非対応**
     - 任意の4体相互作用（UHFrソルバーのみ対応）

.. note::

   ``InterAll``\ 形式はk空間ソルバー (RPA/FLEX) では利用できません。
   ``InterAll``\ で記述される相互作用は、上記の個別の相互作用型に
   分解して指定してください。


相互作用の運動量依存性（長距離相互作用）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

相互作用はWannier90形式の入力ファイルで指定します。
各行の形式は\ ``rx ry rz a b Re Im``\ であり、
``(rx, ry, rz)``\ は実空間の格子ベクトルです。

**オンサイト相互作用** (``rx = ry = rz = 0``\ のみ):

FFT変換後、すべてのq点で同一の値を持つ
q非依存な相互作用\ :math:`W(\mathbf{q}) = W_0`\ となります。
現在のサンプルはすべてこのケースです。

**長距離相互作用** (非零の\ ``(rx, ry, rz)``\ を含む場合):

FFT変換により自動的にq依存の相互作用となります:

.. math::

   W(\mathbf{q}) = \sum_{\mathbf{r}} W(\mathbf{r})\, e^{+i\mathbf{q}\cdot\mathbf{r}}

例えば、最近接サイト間のクーロン相互作用を含める場合は、
相互作用ファイルに\ ``(1,0,0)``\ や\ ``(0,1,0)``\ 等の格子ベクトルを持つ
エントリを追加します。

.. note::

   連続的な\ :math:`1/r`\ クーロンポテンシャルを自動的に離散化する機能は
   ありません。各格子点での相互作用の値をユーザーが明示的に
   入力ファイルに指定する必要があります。


スピン・電荷チャネル分解の制約
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FLEXソルバーは、自己エネルギーの計算において相互作用テンソルを
スピンチャネルとチャネルに分解します。
この分解では、4体相互作用テンソル
:math:`W_{\alpha\sigma,\beta\sigma',\alpha\sigma,\beta\sigma'}`
を2体の縮約形式\ :math:`W_{\alpha\sigma,\beta\sigma'}`\ に変換します。

具体的には、同一スピン成分と異スピン成分に分離されます:

.. math::

   U_s &= W_{\mathrm{cross}} - W_{\mathrm{same}} \\
   U_c &= W_{\mathrm{cross}} + W_{\mathrm{same}}

ここで\ :math:`W_{\mathrm{same}}`\ は同一スピン間、
:math:`W_{\mathrm{cross}}`\ は異スピン間の相互作用です。

この縮約は **密度-密度型相互作用** に対して正確です。
``CoulombIntra``, ``CoulombInter``, ``Hund``, ``Ising``
はすべて密度-密度型であり正しく扱われます。
一方、\ ``Exchange``\ と\ ``PairHop``\ は密度-密度頂点を **一切持たない** ため、
この縮約では全く表現できません。``reduced``\ でこれらを与えると
ソルバーは\ ``ValueError``\ を送出し、``calc_scheme = "general"``\ への切り替えを
案内します（``auto``\ は自動的に general を選択します）。``PairLift``\ の
粒子-正孔頂点は厳密にゼロなので、どのスキームでも受理され、チャネルに
現れないことは厳密です。


スピン自由度の扱い（spin-freeモード）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

FLEXソルバーはデフォルトで **spin-freeモード** で動作します。
このモードでは SU(2) スピン対称性を仮定し、
計算量を削減します。

spin-freeモードでは:

- グリーン関数は軌道空間のみで表現されます
  (形状: ``(1, nmat, nvol, norb, norb)``)
- 感受率や有効相互作用は内部的にスピン軌道空間
  (``nd = norb × ns``) に膨張されて計算されます
- 自己エネルギーの計算後、SU(2)対称性により保証される
  :math:`\Sigma_{\uparrow\uparrow} = \Sigma_{\downarrow\downarrow}`,
  :math:`\Sigma_{\uparrow\downarrow} = 0`\ の性質を利用して
  軌道空間に縮約されます

.. note::

   spin-freeモードは常磁性状態（磁気秩序のない状態）を前提としています。
   磁気秩序相の記述にはスピン自由度を陽に扱う拡張が必要です。
