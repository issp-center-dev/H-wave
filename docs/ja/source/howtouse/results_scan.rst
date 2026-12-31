.. _results_scan:

*************************************
複数の計算の観測量の表
*************************************

``hwave.results.scan`` は、多数の計算から同じ観測量を読み、一つの表
（ ``ScanTable`` ）として返します。行は計算ごと、列はパラメータまたは観測量ごとです。
読めなかった値は欠損値として残り、その理由が ``Problem`` として記録されます。
一つの計算が失敗しても、表の作成は止まりません。

.. contents::
   :local:
   :depth: 1

最初の表
========

パラメータ点ごとにディレクトリを分け（ ``sweep/T0.10``\ 、 ``sweep/T0.12``\ 、
...）、それぞれで ``hwave`` と ``hwave_sc`` を実行してから、表にします:

.. code-block:: python

   import hwave.results as hr

   table = hr.scan(hr.find_runs("sweep"), params=["T", "filling"],
                   observables=["lambda", "chi_s_max", "chi_s_max_q"])
   table.to_records()

``find_runs`` は ``sweep`` の下の入力ファイルをパスの順に並べて返し、行はその順に
なります。超伝導のチュートリアル（ ``docs/tutorial/Hubbard/SC``\ 。RPA の計算の
あとに ``hwave_sc``\ ）の入力を 8×8 のメッシュ（ ``CellShape = [8, 8, 1]``\ 、
``Nmat = 64``\ ）で計算すると、一つの行は次のようになります::

   {'path': '/.../sweep/T0.10/input.toml', 'mode': 'RPA', 'T': 0.1,
    'filling': 0.75, 'lambda': 0.722338557, 'chi_s_max': 3.63008476...,
    'chi_s_max_q': (-0.5, 0.0, 0.0)}

``print(table)`` は一行の要約を表示します（例: ``ScanTable(3 rows × 7 columns;
problems: 0 error, 0 warning, 0 info)``\ ）。Jupyter では表が HTML で表示されます。
最初の 500 行、メッセージごとにまとめたエラーと警告（最初の 50 件の後は
「… and N more」の一行）、モードによって定義されないセルが示されます。

``observables=`` を省くと、 ``scan`` は ``hr.DEFAULT_OBSERVABLES`` の 20 個の
組み込み観測量を読みます。組み込み観測量はそれぞれ一部のモードにだけ適用され、
それ以外の行のセルは単に空になります。そのため既定の表は、どんな計算の集まりに
対しても手早い一覧になります。

行と列
======

``targets``\ （最初の引数）は計算のリストです。各要素は ``Run``\ 、入力 TOML
ファイルのパス、または計算のディレクトリ（ ``discover_run`` で開きます）です。
パスや ``Run`` を一つだけ渡すと拒否されます。リストに入れてください。列は次の順に
並びます:

- ``path``: 入力ファイル。入力ファイルなしで開いた計算では、そのディレクトリ。
- ``mode``: ``[mode] mode``\ （入力ファイルがなければ None）。
- パラメータ、続いて観測量（指定した順）。

列の名前は一度しか使えません。同じ名前を二度使うと、計算を一つも開く前に
``ValueError`` になります。

各列には型があります（ ``table.types[name]``\ 、 ``hr.COLUMN_TYPES`` のいずれか）:

.. list-table::
   :header-rows: 1
   :widths: 15 45 40

   * - 型
     - 値
     - 欠損値
   * - ``"float"``
     - float。int は float として格納されます。
     - NaN
   * - ``"int"``
     - int（bool は受け付けません）。
     - None
   * - ``"bool"``
     - True または False。
     - None
   * - ``"str"``
     - 文字列。
     - None
   * - ``"q"``
     - 波数ベクトル。有限な float 三つのタプルで、単位は逆格子ベクトルです。
     - None
   * - ``"object"``
     - パラメータ専用（カスタム観測量では使えません）。 ``CellShape`` のように、
       値に共通のより単純な型がないパラメータ。None、bool、int、float、str、
       ``Fraction``\ 、日付と時刻の値、およびそれらのタプル（リストはタプルとして
       格納）。すべてのセルを不変に保つため、 ``Fraction`` や日付・時刻のクラスの
       サブクラス、および ``datetime.timezone`` 以外の tzinfo は拒否されます。
     - None

表は読み出し専用です:

- ``table.names`` は列名です。
- ``table.columns[name]`` は 1 次元の numpy 配列です。 ``"float"`` の列は
  ``float64``\ 、それ以外の列は object 配列です。
- ``table.row(i)`` は ``i`` 行目を dict で、 ``table.to_records()`` はすべての行を
  返します。どちらでも float の欠損値は NaN なので、 ``is None`` ではなく
  ``math.isnan`` で判定してください。
- ``table.problems`` は記録された問題です（ `欠損値と問題`_ を参照）。
- ``table.undefined[name]`` は、その列が適用されない行の一覧です。
- ``table.meta`` は表の作り方を記録します: ``legacy``\ 、 ``order_options``\ 、
  ``order_options_ignored``\ 、 ``point_group``\ 、 ``lattice_tol``\ （ `点群の列`_
  を参照）、 ``reader_version``\ 、 ``builtin_columns``\ 。 ``builtin_columns``
  は組み込みの観測量で読んだ列を表の順に並べたタプルです（組み込みと同じ名前の
  独自の観測量は含みません）。表をエクスポートするとき（ ``export_scan``\ ）、
  組み込みの単位はこれらの列にだけ付きます。

列に書き込むと ``ValueError`` になります（配列は読み出し専用です）。値を変える
には ``numpy.array(table.columns[name])`` でコピーしてください。二つの表の
``==`` は同一性の比較です。同じ計算を二度 scan した表は別のオブジェクトなので、
``to_records()`` どうしを比べてください（そこでは NaN は NaN と等しくなりません）。

``lambda`` は Python の予約語なので ``record["lambda"]`` と書きます。pandas では
``pandas.DataFrame(table.to_records())`` でデータフレームになります。そこでも
``df["lambda"]`` を使ってください（ ``df.lambda`` は構文エラーです）。

パラメータ
==========

``params`` には ``[mode.param]`` のキーを指定します。各キーは ``Run.param`` で、
その計算のソルバーと同じ規則で読まれます。ソルバーのモードでは大文字小文字を
区別せず、入力にキーがなければソルバーの既定値になります。名前だけを指定すると、
列の型は値から決まります: ``"bool"``\ 、 ``"int"``\ 、 ``"float"``\ （int と float が
混在する場合）、 ``"str"``\ 、それ以外は ``"object"``\ 。値が一つもない列も
``"object"`` になります。 ``("T", "float")`` のように ``(name, type)`` の組を
指定すると型が固定されます。固定した型に合わない値は欠損値になり、 ``error`` の
問題が記録されます。

入力に設定がなく、ソルバーの既定値もないキーは None になります。そのため名前を
綴り間違えると、問題は記録されずに None ばかりの ``"object"`` の列になります。
scan の後で ``table.types`` を確認してください。 ``params=[("U", "float")]`` の
ように型を固定すると、そのような列は NaN ばかりの float の列になります。
``Run.param`` が例外を送出した場合はセルが欠損値になり、例外は読み込み関数の
場合と同じく記録されます（ `例外と strict モード`_ を参照）。

同じ表の観測量と同じ名前のパラメータは使えません。エラーメッセージは、別の名前の
カスタム観測量としてそのパラメータを読む方法を示します。

``[mode.param]`` のキーでない値
-------------------------------

計算を決める量の中には ``[mode.param]`` のキーでないものもあります。たとえば
相互作用の強さは相互作用ファイル（ここでは ``CoulombIntra``\ ）にあります。
このような値はカスタム観測量、つまり ``(name, type, callable)`` のタプルで
読みます。 ``callable(run)`` はその計算の列 ``name`` の値を返します。

.. code-block:: python

   import hwave.results as hr

   def onsite_u(run):
       """The CoulombIntra value of orbital 1 at R = 0 (the interaction
       file of a UHFk, RPA or FLEX input)."""
       files = run.config["file"]["input"]["interaction"]
       path = run.root / files.get("path_to_input", "") / files["CoulombIntra"]
       for line in path.read_text().splitlines():
           words = line.split()
           if len(words) == 7 and words[:5] == ["0", "0", "0", "1", "1"]:
               return float(words[5])
       raise ValueError("no on-site entry of orbital 1 in {}".format(path))

   table = hr.scan(hr.find_runs("sweep"), params=["T", "filling"],
                   observables=["lambda", ("U_intra", "float", onsite_u)])

チュートリアルの計算では ``U_intra`` の列は 0.4 になります。

カスタム観測量
==============

カスタム観測量は ``(name, type, callable)`` のタプルです。 ``type`` は
``"str"``\ 、 ``"int"``\ 、 ``"float"``\ 、 ``"bool"``\ 、 ``"q"`` のいずれかです
（ ``"object"`` はパラメータ専用です）。
``scan`` は開いた ``Run`` を引数として、行ごとに一度この関数を呼びます。入力
ファイルなしで開いた計算に対しても呼びます。戻り値は次のように扱われます:

- ``None`` は欠損値になり、問題は記録されません。
- 型の合わない値（ ``"int"`` の列への bool、NaN を含む q など）は欠損値になり、
  ``error`` の問題が記録されます。
- ``"q"`` の値は、有限な実数三つの Python のタプルまたはリストでなければ
  なりません。numpy 配列は拒否されます。 ``tuple(float(x) for x in q)`` を
  返してください。
- float の NaN は NaN として格納され、欠損値と区別できません。「値なし」には
  None を返してください。
- 関数が ``hr.ResultsError`` または ``ValueError`` を送出した場合、失敗は記録
  されます（ `例外と strict モード`_ を参照。入力ファイルなしで開いた計算では
  ``run.param`` が ``hr.MissingConfigError`` を送出し、 ``needs_input`` の情報に
  なります）。それ以外の例外（ ``TypeError``\ 、 ``KeyError``\ 、 ``OSError``
  など）はそのまま伝わり、表の作成が止まります。これらはたいてい関数の不具合を
  意味します。失敗を記録させたい場合は ``ValueError`` を送出してください。

たとえば、静的 RPA 極を越えた点に印を付ける列（\ :ref:`bond_rpa_pole`\ を参照。
組み込みの列はまだありません。\ ``hwave_sc``\ を使わない FLEX だけのスキャンでは、代わりに
``hr.read_spin_charge(run).meta``\ 、スピン軌道の計算では\ ``hr.read_chiq(run).meta``\ を
読みます）は次のように作れます。

.. code-block:: python

   past = ("rpa_past_pole", "bool",
           lambda run: hr.read_pairing_eigenvalues(run).meta.get("rpa_past_pole", False))
   table = hr.scan(hr.find_runs("sweep"), observables=["lambda", past])

組み込み観測量
==============

``hr.OBSERVABLES`` は、すべての組み込み観測量の名前から列の型への対応を、表の
順に保持します。 ``hr.DEFAULT_OBSERVABLES`` は既定で読む名前の一覧です（最初の
20 個、この順）。最後の二つ、 ``gap_symmetry`` と ``gap_symmetry_weight`` は
要求したときだけ読まれ、 ``point_group=`` が必要です（ `点群の列`_ を参照）。

.. list-table::
   :header-rows: 1
   :widths: 22 8 18 52

   * - 名前
     - 型
     - モード
     - 定義
   * - ``scf_status``
     - str
     - UHFr, UHFk, FLEX
     - ``read_scf_status(run).status``: ``"converged"``\ 、
       ``"not_converged"``\ 、 ``"failed"``\ 、 ``"unknown"``\ 、 ``"not_run"``\ 。
   * - ``scf_converged``
     - bool
     - UHFr, UHFk, FLEX
     - ``"converged"`` なら True、 ``"not_converged"`` なら False、それ以外は
       欠損値。
   * - ``scf_residual``
     - float
     - UHFr, UHFk, FLEX
     - 最後の SCF ステップの残差。その残差が NaN または無限大だった場合は NaN で、
       ``not_converged`` の情報が付きます。
   * - ``scf_iterations``
     - int
     - UHFr, UHFk, FLEX
     - 実行された SCF のステップ数。
   * - ``energy_total``
     - float
     - UHFr, UHFk
     - エネルギーファイルの ``Energy_Total``\ 。FLEX は全エネルギーを出力しません。
   * - ``ncond``
     - float
     - UHFr, UHFk, FLEX
     - エネルギーファイルの ``NCond``\ 。
   * - ``mu``
     - float
     - UHFr, UHFk, FLEX
     - エネルギーファイルの ``ChemicalPotential``\ 。ファイルに複数ある場合
       （グループまたはスピンブロックごと）は欠損値になり、それらの名前を挙げた
       ``multi_valued`` の情報が付きます。
   * - ``m_uniform``
     - float
     - UHFr, UHFk, FLEX
     - :math:`|M|`\ 、 :math:`M = N_\mathrm{site}^{-1}\sum_s S_s`\ 。サイトあたりの
       一様磁化です。FLEX では、エネルギーファイルの :math:`|(S_x, S_y, S_z)|` を
       セルのサイト数と ``prod(CellShape)`` の積で割った値です。FLEX は、一体項が
       スピンの添字を持つ実行（ ``enable_spin_orbital`` またはスピンを区別する
       9 列の Transfer）では ``Sx`` と ``Sy`` も出力します。ファイルにあれば
       常にそれらを使い、どちらもなければ 0 とします（ `FLEX の一様磁化`_ を
       参照）。
   * - ``m_staggered``
     - float
     - UHFr, UHFk
     - :math:`|M(q_\mathrm{AF})|`\ 。 :math:`q_\mathrm{AF}` は格子が広がる各軸で
       1/2 です。それらの軸に沿ってセルが偶数である必要があり、そうでなければ
       欠損値になり ``unavailable`` の問題が付きます。
   * - ``m_ordering_q``
     - q
     - UHFr, UHFk
     - 磁気セルの :math:`Q`\ （ :math:`Q = 0` を含む）のうち :math:`|M(Q)|` が
       最大のもの。振幅が下限以下なら None（ `秩序変数のオプション`_ を参照）。範囲は
       :math:`(-1/2, 1/2]`\ 。
   * - ``mean_local_moment``
     - float
     - UHFr, UHFk
     - :math:`N_\mathrm{site}^{-1}\sum_s |S_s|`\ 。
   * - ``charge_order``
     - float
     - UHFr, UHFk
     - 磁気セルの :math:`Q \ne 0` にわたる :math:`|\delta n(Q)|` の最大値。
   * - ``charge_order_q``
     - q
     - UHFr, UHFk
     - ``charge_order`` を与える :math:`Q \ne 0`\ 。振幅が下限以下なら None
       （ `秩序変数のオプション`_ を参照）。範囲は :math:`(-1/2, 1/2]`\ 。
   * - ``lambda``
     - float
     - ``[eliashberg]`` テーブルのある任意のモード
     - ``hwave_sc`` の最大固有値（ ``read_pairing_eigenvalues(run).leading``\ ）。
       設定したセクターで実部が最大のものです。モードによらず、最上位の
       ``[eliashberg]`` テーブル（大文字小文字を区別）があれば定義されます。
       固有値ソルバーが収束しなかった場合や、計算した状態のどれもチャネルに
       属さない場合は NaN で、 ``not_converged`` の警告が
       付きます。収束のフラグを記録していない古い形式のファイルでは、値は警告
       なしで返ります（ ``legacy`` の情報だけが付きます）。
   * - ``chi_s_max``, ``chi_c_max``
     - float
     - RPA, FLEX
     - 静的な ``chi_s_total``\ （ ``chi_c_total``\ ）の実部の q にわたる最大値
       （ ``chi_peak(sc, channel=...).value``\ ）。
   * - ``chi_s_max_q``, ``chi_c_max_q``
     - q
     - RPA, FLEX
     - その最大値の q。範囲は :math:`[-1/2, 1/2)`\ 。
   * - ``chi_s_min_static``, ``chi_c_min_static``
     - float
     - RPA, FLEX
     - 静的な合計の実部の q にわたる最小値。負の値には ``instability`` の警告が
       付きます。

秩序変数の列は ``read_uhfr_order_parameters`` と ``read_uhfk_order_parameters``\ 、
感受率の列は ``read_spin_charge`` と ``chi_peak``\ 、 ``lambda`` は
``read_pairing_eigenvalues`` に従います。定義と規約はこれらの関数の docstring と
:doc:`ho-index` にあります。

点群の列
--------

.. list-table::
   :header-rows: 1
   :widths: 22 8 18 52

   * - 名前
     - 型
     - モード
     - 定義
   * - ``gap_symmetry``
     - str
     - ``[eliashberg]`` テーブルを持つすべてのモード
     - ``hwave_sc`` のギャップの重みが最大の既約表現
       （ ``gap_symmetry(run, point_group=...).dominant``\ 。たとえば
       ``"B1"``\ ）。
   * - ``gap_symmetry_weight``
     - float
     - ``[eliashberg]`` テーブルを持つすべてのモード
     - その重み（0 以上 1 以下）。

これらは ``hr.DEFAULT_OBSERVABLES`` に含まれません。名前で要求し、
``point_group="C4v"`` または ``"C6v"`` を指定してください。どちらの列もなしに
``point_group=`` を指定したり、 ``point_group=`` なしにどちらかの列を要求したり
すると、どの計算も開く前に ``ValueError`` になります。群は
``table.meta["point_group"]`` に記録されます。 ``lattice_tol=``\ （既定値 1e-6、
1e-3 以下）は ``gap_symmetry`` に渡され、どちらかの列と一緒のときだけ受け付け
られ、 ``table.meta["lattice_tol"]`` に記録されます。対象は 1 軌道でスピン軌道結合の
モードでない計算だけで、それ以外の計算は ``error`` になります。群は利用者が選び、
ハミルトニアンの対称性は検査しません。 :doc:`results_symmetry` を参照してください。

単位
----

- スピンの単位は :math:`\hbar` で、エネルギーファイルの ``Sz`` と同じです
  （完全に偏極したスピン 1/2 のサイトは 1/2）。
- ``charge_order`` はサイトあたりの電子数です。 ``ncond`` はエネルギーファイルの
  ``NCond`` そのもので、UHFr ではクラスター全体、UHFk と FLEX では格子全体
  （全セル）の合計です。
- ``energy_total`` と ``mu`` の単位は Transfer のエネルギーの単位です。
- 感受率の単位は Transfer のエネルギーの逆数で、(超)セルあたりの値です。
  ``SubShape`` がある場合、合計は超セルの軌道にわたります。
- ``lambda`` と ``gap_symmetry_weight`` は無次元です。

q の範囲
--------

二種類の q の列は異なる範囲を使います。各列は、その読み込み関数が返す値を
そのまま保持します:

- ``chi_s_max_q`` と ``chi_c_max_q`` は :math:`[-1/2, 1/2)`\ 、感受率ファイルの
  q メッシュの範囲です。
- ``m_ordering_q`` と ``charge_order_q`` は :math:`(-1/2, 1/2]`\ 、磁気セルの
  波数ベクトルの範囲です。

そのため正方格子の反強磁性点は、χ の列では ``(-0.5, -0.5, 0.0)``\ 、秩序の列では
``(0.5, 0.5, 0.0)`` になります。q は 1 を法として比べてください。たとえば
一つの範囲にそろえます:

.. code-block:: python

   import numpy as np

   def wrap(q):
       """q in [-1/2, 1/2) on every axis."""
       return tuple(float(x) for x in np.mod(np.add(q, 0.5), 1.0) - 0.5)

   wrap((0.5, 0.5, 0.0)) == wrap((-0.5, -0.5, 0.0))   # True

秩序変数のオプション
--------------------

秩序変数の列の一部は、サイトと格子の情報を必要とします。それらは
``order_options``\ （ ``hr.ORDER_OPTION_KEYS`` のキーを持つ dict）で与えます。
各モードが受け取るのは一部のキーだけです:

.. list-table::
   :header-rows: 1
   :widths: 15 35 50

   * - モード
     - 受け取るキー
     - 用途
   * - UHFr
     - ``site_positions``\ 、 ``lattice_shape``\ 、 ``order_floor``
     - ``m_staggered``\ 、 ``m_ordering_q``\ 、 ``charge_order``\ 、
       ``charge_order_q``\ （ ``site_positions`` と ``lattice_shape`` がないと
       セルは欠損値になり、行ごとに一つ ``needs_option`` の情報が付きます。
       ``order_floor`` は省略できます）
   * - UHFk
     - ``site_of_orbital``\ 、 ``site_positions``\ 、 ``order_floor``
     - すべての秩序の列: ``site_of_orbital`` はセル内の一つの位置の軌道を
       サイトにまとめ（既定は軌道ごとに一サイト）、 ``site_positions`` は
       サイトの Geometry 上の中心の代わりに使われます。 ``order_floor`` は
       省略できます（ ``m_ordering_q``\ 、 ``charge_order_q`` 用）
   * - FLEX
     - ``site_of_orbital``
     - セルあたり複数の軌道を持つ計算の ``m_uniform``\ （ないと軌道ごとに一サイト
       とみなし、 ``needs_option`` の情報がその旨を示します）
   * - RPA、その他
     - なし
     - （指定したキーはすべて無視されたものとして挙げられます）

同じオプションが表のすべての行に使われるので、同じ格子の計算をまとめて表にして
ください。 ``table.meta["order_options_ignored"]`` は、表にある各モードについて、
そのモードが受け取らない指定済みのキーを挙げます。未知のキーは ``ValueError``
になります。

``order_floor`` は、振幅がそれ以下のとき ``m_ordering_q``\ （ħ 単位）と
``charge_order_q``\ （電子数）を None にする下限です。指定しなければ、各計算の最後の
SCF ステップの残差 :math:`R` から次のように決まります:

.. math::

   \min\left[\max\left(20 B, 10^{-10}\right), 10^{-3}\right],
   \qquad B = \frac{R\, g}{2} \sqrt{\frac{2m}{N_\mathrm{site}}}

ここで :math:`g` はグリーン関数の要素数（ :math:`N` サイトの UHFr では
:math:`4 N^2`\ 、UHFk では磁気セルの数と、磁気セル一つのスピン軌道の数の 2 乗の積）、
:math:`N_\mathrm{site}` は磁気セルのサイト数、 :math:`m` は一サイトの軌道数の最大値
です。 :math:`B` は最後のステップで振幅が変わりうる最大の大きさです。自己無撞着解まで
の距離は 1 ステップの変化より大きいので、係数 20 を掛けます。残差が分からないときの
下限は :math:`10^{-10}` です。上限があるため、 :math:`10^{-3}` を超えるモーメント
には、収束しなかった計算でも必ず秩序ベクトルが付きます。より小さなモーメントを調べる
ときは ``order_floor``\ （0 以上の数。そのままの値を使います）を、たとえば
``order_options={"order_floor": 1e-6}`` のように指定してください。小さな値を指定しても
変わるのは表示の基準だけで、計算の精度は変わりません。小さなモーメントを確かめるには
``EPS`` を大きくしてください。 ``order_floor`` を指定した計算には ``order_floor`` の info は付きません。
振幅そのもの（ ``m_staggered``\ 、 ``charge_order`` など）は下限によりません。読み込み関数
``read_uhfr_order_parameters`` と ``read_uhfk_order_parameters`` も同じ引数
``order_floor`` を受け取り、使った下限を ``meta["order_floor"]`` と
``meta["order_floor_source"]`` に記録します。

FLEX の一様磁化
---------------

FLEX の計算では

.. math::

   m_\mathrm{uniform} = \frac{|(S_x, S_y, S_z)|}
   {N_\mathrm{site} \times \mathrm{prod(CellShape)}}

です。 :math:`S_x, S_y, S_z` はエネルギーファイルの格子全体の合計、
:math:`N_\mathrm{site}` はセルのサイト数です。単位は UHF と同じく :math:`\hbar`
です（完全に偏極したスピン 1/2 のサイトは 1/2）。 :math:`N_\mathrm{site}` は
入力の Geometry ファイル（その物理軌道）から求めるので、入力ファイルが必要です。
既定では軌道ごとに一サイトです。二つの軌道で一つのサイトになる場合はまとめます:

.. code-block:: python

   table = hr.scan(hr.find_runs("flex_sweep"), observables=["m_uniform"],
                   order_options={"site_of_orbital": [0, 0]})

``Sz`` のないエネルギーファイル、 ``Sx`` と ``Sy`` のないスピン軌道の計算、
どちらか一方しかないファイルは ``error`` になります。

欠損値と問題
============

セルが空になる理由は三つあります:

- **観測量が適用されない。** たとえば UHFk の計算の χ の列、 ``[eliashberg]``
  テーブルのない ``lambda``\ 、FLEX の計算の ``energy_total`` です。これは
  エラーではありません。その行は ``table.undefined[name]`` に挙げられ、問題は
  記録されません。
- **値が読めなかった。** ``Problem`` が理由を示します。
- **カスタム観測量が None を返した。**

``Problem`` のフィールドは ``row``\ 、 ``column``\ （ ``columns`` の最初の要素）、
``columns``\ 、 ``kind``\ 、 ``severity``\ （ ``"error"``\ 、 ``"warning"``\ 、
``"info"``\ ）、 ``message``\ 、 ``exception``\ （捕捉した例外のクラス、または
None）です。 ``columns`` は、その問題が影響する要求された列をすべて表の順に
挙げます。たとえば ``energy.dat`` が一つないと、 ``energy_total``\ 、 ``ncond``\ 、
``mu`` を挙げた問題が一つ記録されます（三つではありません）。ある列の問題は
``p.column == col`` ではなく ``col in p.columns`` で選んでください:

.. code-block:: python

   lam = [p for p in table.problems if "lambda" in p.columns]
   bad = [p for p in table.problems if p.severity != "info"]

列の順は固定です: ``path``\ 、 ``mode``\ 、パラメータ、観測量。問題は行の順
（行のない問題が先）、次に ``column`` の位置の順（列のない問題が先）、最後に記録
された順に並びます。HTML の表示はエラーと警告だけを挙げます。info は
``table.problems`` にあります。

種類（ ``hr.PROBLEM_KINDS``\ ）と、そのときのセルの扱い:

.. list-table::
   :header-rows: 1
   :widths: 18 13 14 55

   * - 種類
     - 重要度
     - セル
     - 条件
   * - ``error``
     - error
     - 欠損
     - 読み込み関数、 ``Run.param`` またはカスタム観測量が例外を送出した
       （ `例外と strict モード`_ を参照）。値が列の型に合わなかった。対象を
       開けなかった（その行にはパスだけが入り、 ``column`` は None、
       ``columns`` は空）。
   * - ``missing_output``
     - warning
     - 欠損
     - 出力ファイルが設定されていないか、書かれていない
       （ ``MissingOutputError``\ ）。
   * - ``not_converged``
     - warning
     - 保持
     - その行の SCF が収束しなかった（後述）。また ``hwave_sc`` の固有値
       ソルバーが収束しなかった、またはチャネルの状態が得られなかった
       （ ``lambda`` は NaN）。info として: 最後の SCF の
       残差が有限でなかった（ ``scf_residual`` は NaN）。
   * - ``instability``
     - warning
     - 保持
     - あるチャネルの静的な χ の最小値が負（後述）。
   * - ``unavailable``
     - info または warning
     - 欠損
     - そのセルでは staggered 磁化が存在しない。格子が広がるどの軸に沿っても
       一サイトのセル（通常の強磁性のセル）では info、そのような軸に沿って奇数の
       セルでは warning。
   * - ``needs_option``
     - info
     - 欠損（FLEX の ``m_uniform`` は保持）
     - ``order_options`` のキーが足りない（ `秩序変数のオプション`_ を参照）。
   * - ``needs_input``
     - info
     - 欠損
     - 入力ファイルなしで開いた計算。入力を必要とする要求された列をすべて
       一つの問題が挙げます。 ``MissingConfigError`` の場合も。
   * - ``no_q_in_cell``
     - info
     - 欠損
     - 磁気セルに :math:`Q \ne 0` がなく、電荷秩序を測れない
       （ ``charge_order``\ 、 ``charge_order_q``\ ）。
   * - ``multi_valued``
     - info
     - 欠損
     - 化学ポテンシャルが複数ある（ ``mu``\ ）。
   * - ``legacy``
     - info
     - 保持
     - 古い形式のファイルを読んだ（ ``legacy=True``\ ）。
   * - ``su2_broken``
     - info
     - 保持
     - χ のスピン上向きと下向きのブロックが異なる。値はスピン上向きの行の
       ものです。
   * - ``order_floor``
     - info
     - 欠損（ベクトルを省いた場合）、または保持（下限が上限に達し、ベクトルを
       表示した場合）
     - 残差から決めた下限によって、下限の 1/20 と :math:`10^{-10}` をともに
       超える振幅の秩序ベクトル（ ``m_ordering_q``\ 、 ``charge_order_q``\ ）が
       省かれた（どちらか一方でも超えない振幅では info は付かない）。または、下限が上限
       :math:`10^{-3}` に達していて、表示した秩序ベクトルは、振幅がそれを大きく
       超えなければ雑音の可能性がある（ `制限`_ を参照）。

警告が付いた値も残ります。警告は値の読み方を示すもので、値を隠しはしません。

None と NaN
-----------

欠損値は ``"float"`` の列では NaN、それ以外の列では None です。読み込み関数や
カスタム観測量が返す float の NaN（固有値ソルバーが収束しなかったときの
``lambda`` など）も NaN です。値のある行だけを残すには両方を調べます:

.. code-block:: python

   import math

   def present(value):
       return value is not None and not (isinstance(value, float)
                                         and math.isnan(value))

   rows = [r for r in table.to_records() if present(r["lambda"])]

値がない理由は、その行の問題が示します。

収束しなかった計算
------------------

状態が ``"not_converged"`` または ``"failed"`` の UHFr、UHFk、FLEX の計算では、
``scan`` は行ごとに一つ ``not_converged`` の警告を記録します。警告は要求された
SCF 由来の列の最初のものに付き、それらすべてを挙げます。SCF 由来の列は
``scf_*``\ 、エネルギー、秩序の列で、FLEX の計算に限り ``lambda``\ 、点群の列、
χ の列も含みます。状態は ``scf_*`` の列を要求していなくても読まれます。次の場合は
この警告は付きません:

- SCF 由来の組み込みの列を一つも要求していない（カスタム観測量だけの表。状態を
  見るには ``"scf_status"`` を加えてください）。
- 状態が読めない（要求されていれば ``scf_*`` の列がその失敗を示します）。
- RPA モードの ``hwave_sc`` の入力（後述）。

``lambda`` が SCF 由来になるのは、 ``[eliashberg]`` テーブルを持つ FLEX モードの
入力だけです。このとき ``hwave_sc`` はその計算自身の最後の反復を使います。
別の計算の FLEX アーカイブを読み込む RPA モードの ``hwave_sc`` の入力は対象外
です。 ``scan`` にはその別の計算の収束状況が見えないので、自分で確認してください。

収束しなかった計算では、秩序の列がそれ自体の読み込みで ``error`` になって欠損する
こともあります。秩序変数の読み込みは 1e-10 以内でエルミートな密度を要求しますが、
収束しなかった計算の最後の反復はこれを満たさないことがあります。その場合、行には
``not_converged`` の警告に加えて、秩序の列に対する ``error`` が一つ付きます。

不安定性
--------

``chi_s_min_static`` と ``chi_c_min_static`` は、静的な実部の q にわたる最小値です。
最小値が負のチャネルごとに、 ``scan`` は最小値を与える q を示す ``instability``
の警告を一つ付けます。 ``chi_peak`` の ``note`` と同じく、判定は ``min < 0`` の
厳密な比較で、許容誤差はありません。

負の値は極を越えた可能性を示しますが、符号だけでは判定できません。 ``Nmat`` に
対する収束と高振動数の裾の扱いを確認してください。-1e-16 のような丸め誤差でも
警告が出ます。上下スピンのブロックが異なる場合（ ``su2_broken`` ）、応答行列が
正定値でも上向きスピンの行の和は負になりえます。ピークを解釈する前に、
``read_chiq`` の結果に ``density_block`` を使って四つのブロックを確認してください。
例えば、電荷応答は上下両方の行の和ですが、上向きスピンの行を使う規約では
``chi_c_total`` は上向きの行だけを足し合わせます。

入力ファイルのない計算
----------------------

入力ファイルのない計算のディレクトリは、 ``discover_run`` が出力ファイルから
開きます。そのような行は、入力を必要としない列 ``scf_*``\ 、 ``energy_total``\ 、
``ncond``\ 、 ``mu`` だけを読みます。 ``mode`` とパラメータは空になります。
パラメータとそれ以外の要求された組み込みの列を一つの ``needs_input`` の情報が
挙げます。カスタム観測量は呼ばれます。

例外と strict モード
--------------------

``strict=True`` を指定すると、 ``scan`` は、問題としては error か warning に
なるはずの最初の例外を、記録せずに送出します:

.. list-table::
   :header-rows: 1
   :widths: 30 34 18 18

   * - 送出元
     - 例外
     - 記録
     - ``strict=True``
   * - 対象を開くとき
     - ``ResultsError``\ 、 ``OSError``\ 、 ``ValueError``
     - ``error``\ （パスだけの行）
     - 送出
   * - ``Run.param``\ 、組み込みの読み込み関数、カスタム観測量
     - ``MissingOutputError``
     - ``missing_output`` の警告
     - 送出
   * - 同上
     - ``MissingConfigError``
     - ``needs_input`` の情報
     - 記録
   * - 同上
     - それ以外の ``ResultsError``\ 、 ``ValueError``\ （ ``LinAlgError`` を含む）
     - ``error``
     - 送出
   * - 組み込みの読み込み関数のみ
     - ``OSError``\ 、 ``EOFError``\ 、 ``zipfile.BadZipFile``\ （壊れたファイル）
     - ``error``
     - 送出
   * - すべて
     - それ以外の例外（カスタム観測量では ``OSError`` も）
     - 記録しない
     - そのまま伝わる

``Problem.exception`` は捕捉した例外のクラスを保持し、 ``strict=True`` は元の
例外オブジェクトを送出します。例外から生じない問題は送出されません: 型の合わない
値、 ``not_converged`` と ``instability`` の警告、 ``unavailable``\ 、
``legacy``\ 、 ``su2_broken``\ 、その他すべての info です。

制限
----

- **小さなモーメントの秩序ベクトル。** 秩序のない状態の振幅はゼロではなく、計算の
  精度程度の大きさを持ちます。そのため ``m_ordering_q`` と ``charge_order_q`` は、
  振幅が下限以下のとき None になります（ `秩序変数のオプション`_ を参照）。下限より
  小さな本物のモーメントにも秩序ベクトルは付きません。残った振幅が下限を超えるのは
  次の二つの場合です。SCF の収束が遅い磁気不安定性の近くと、不安定性から離れていても、
  大きな格子で閾値が緩いときのように下限が上限 :math:`10^{-3}` に達した場合です
  （常磁性の 16 × 16 格子で ``EPS = 6`` のとき :math:`1.5\times10^{-3}` 残ることが
  あります）。既定の ``EPS = 6`` では、収束した計算でも、それほど大きくない格子で
  上限に達することがあります。秩序ベクトルは、下限によらない ``m_uniform``\ 、
  ``m_staggered``\ 、 ``mean_local_moment``\ 、 ``charge_order`` と合わせて読み、
  これらが小さいときは SCF の閾値を下げて（ ``EPS`` を大きくして）ください。

  残差から決めた下限では、 ``table.problems`` の ``order_floor`` の info が付くのは、
  下限が上限に達しているときに表示したベクトルと、振幅が下限の 1/20 と
  :math:`10^{-10}` をともに超えるのに省かれたベクトルです。
  上限に達しているときは、 :math:`5\times10^{-5}` 以下の振幅は info なしで省かれます。
  表の HTML 表示に info は出ません。読み込み関数を直接使うときは通知がないので、
  ``meta["order_floor"]`` と ``meta["order_floor_source"]`` を確認してください。
- ``order_options`` は表全体で一つです。
- ``legacy=True`` は、それを受け取るすべての読み込み関数に渡されます。
