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
     - ``CellShape`` のように、値に共通のより単純な型がないパラメータ。None、
       bool、int、float、str、 ``Fraction``\ 、日付と時刻の値、およびそれらの
       タプル（リストはタプルとして格納）。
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
  ``order_options_ignored``\ 、 ``reader_version``\ 。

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
``"str"``\ 、 ``"int"``\ 、 ``"float"``\ 、 ``"bool"``\ 、 ``"q"`` のいずれかです。
``scan`` は開いた ``Run`` を引数として、行ごとに一度この関数を呼びます。入力
ファイルなしで開いた計算に対しても呼びます。戻り値は次のように扱われます:

- ``None`` は欠損値になり、問題は記録されません。
- 型の合わない値（ ``"int"`` の列への bool、NaN を含む q など）は欠損値になり、
  ``error`` の問題が記録されます。
- 関数が例外を送出した場合:

  - ``hr.MissingOutputError``: ``missing_output`` の警告。
  - ``hr.MissingConfigError``: ``needs_input`` の情報（入力ファイルなしで開いた
    計算では ``run.param`` がこれを送出します）。
  - それ以外の ``hr.ResultsError``\ 、または ``ValueError``: ``error``\ 。
  - それ以外の例外（ ``TypeError``\ 、 ``KeyError``\ 、 ``OSError`` など）は
    そのまま伝わり、表の作成が止まります。これらはたいてい関数の不具合を意味
    します。失敗を記録させたい場合は ``ValueError`` を送出してください。

組み込み観測量
==============

``hr.OBSERVABLES`` は、すべての組み込み観測量の名前から列の型への対応を、表の
順に保持します。 ``hr.DEFAULT_OBSERVABLES`` は既定で読む名前の一覧です（20 個
すべて、この順）。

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
       常にそれらを使い、どちらもなければ 0 とします。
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
       最大のもの。範囲は :math:`(-1/2, 1/2]`\ 。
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
     - ``charge_order`` を与える :math:`Q \ne 0`\ 。範囲は :math:`(-1/2, 1/2]`\ 。
   * - ``lambda``
     - float
     - ``[eliashberg]`` テーブルのある任意のモード
     - ``hwave_sc`` の最大固有値（ ``read_pairing_eigenvalues(run).leading``\ ）。
       設定したセクターで実部が最大のものです。固有値ソルバーが収束しなかった
       場合は NaN で、 ``not_converged`` の警告が付きます。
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
- ``lambda`` は無次元です。

q の範囲
--------

二種類の q の列は異なる範囲を使います。各列は、その読み込み関数が返す値を
そのまま保持します:

- ``chi_s_max_q`` と ``chi_c_max_q`` は :math:`[-1/2, 1/2)`\ 、感受率ファイルの
  q メッシュの範囲です。
- ``m_ordering_q`` と ``charge_order_q`` は :math:`(-1/2, 1/2]`\ 、磁気セルの
  波数ベクトルの範囲です。

そのため正方格子の反強磁性点は、χ の列では ``(-0.5, -0.5, 0.0)``\ 、秩序の列では
``(0.5, 0.5, 0.0)`` になります。比べる前に一つの範囲にそろえてください:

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
     - ``site_positions``\ 、 ``lattice_shape``
     - ``m_staggered``\ 、 ``m_ordering_q``\ 、 ``charge_order``\ 、
       ``charge_order_q``\ （これらがないとセルは欠損値になり、行ごとに一つ
       ``needs_option`` の情報が付きます）
   * - UHFk
     - ``site_of_orbital``\ 、 ``site_positions``
     - すべての秩序の列: ``site_of_orbital`` はセル内の一つの位置の軌道を
       サイトにまとめ（既定は軌道ごとに一サイト）、 ``site_positions`` は
       サイトの Geometry 上の中心の代わりに使われます
   * - FLEX
     - ``site_of_orbital``
     - セルあたり複数の軌道を持つ計算の ``m_uniform``\ （ないと軌道ごとに一サイト
       とみなし、 ``needs_option`` の情報がその旨を示します）

同じオプションが表のすべての行に使われるので、同じ格子の計算をまとめて表にして
ください。 ``table.meta["order_options_ignored"]`` は、表にある各モードについて、
そのモードが受け取らない指定済みのキーを挙げます。未知のキーは ``ValueError``
になります。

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
``mu`` を挙げた問題が一つ記録されます（三つではありません）。問題は行、次に列の
順に並びます。

.. list-table::
   :header-rows: 1
   :widths: 18 14 68

   * - 種類
     - 重要度
     - 条件
   * - ``error``
     - error
     - 読み込み関数またはカスタム観測量が ``ResultsError`` か ``ValueError`` を
       送出した。値が列の型に合わなかった。対象を開けなかった（その行には
       パスだけが入り、 ``column`` は None、 ``columns`` は空）。
   * - ``missing_output``
     - warning
     - 出力ファイルが設定されていないか、書かれていない
       （ ``MissingOutputError``\ ）。
   * - ``not_converged``
     - warning
     - その行の SCF が収束しなかった（後述）、または ``hwave_sc`` の固有値
       ソルバーが収束しなかった（ ``lambda``\ ）。info として: 最後の SCF の残差が
       有限でなかった（ ``scf_residual``\ ）。
   * - ``instability``
     - warning
     - あるチャネルの静的な χ の最小値が負（後述）。
   * - ``unavailable``
     - info または warning
     - そのセルでは staggered 磁化が存在しない。格子が広がるどの軸に沿っても
       一サイトのセル（通常の強磁性のセル）では info、そのような軸に沿って奇数の
       セルでは warning。
   * - ``needs_option``
     - info
     - ``order_options`` のキーが足りない（ `秩序変数のオプション`_ を参照）。
   * - ``needs_input``
     - info
     - 入力ファイルなしで開いた計算。入力を必要とする要求された列をすべて
       一つの問題が挙げます。 ``MissingConfigError`` の場合も。
   * - ``no_q_in_cell``
     - info
     - 磁気セルに :math:`Q \ne 0` がなく、電荷秩序を測れない
       （ ``charge_order``\ 、 ``charge_order_q``\ ）。
   * - ``multi_valued``
     - info
     - 化学ポテンシャルが複数ある（ ``mu``\ ）。
   * - ``legacy``
     - info
     - 古い形式のファイルを読んだ（ ``legacy=True``\ ）。
   * - ``su2_broken``
     - info
     - χ のスピン上向きと下向きのブロックが異なる。値はスピン上向きの行の
       ものです。

警告が付いた値も残ります。警告は値の読み方を示すもので、値を隠しはしません。

収束しなかった計算
------------------

状態が ``"not_converged"`` または ``"failed"`` の UHFr、UHFk、FLEX の計算では、
``scan`` は行ごとに一つ ``not_converged`` の警告を記録します。警告は要求された
SCF 由来の列の最初のものに付き、それらすべてを挙げます。SCF 由来の列は
``scf_*``\ 、エネルギー、秩序の列で、FLEX の計算に限り ``lambda`` と χ の列も
含みます。状態は ``scf_*`` の列を要求していなくても読まれます。状態が読めない
場合はこの警告は付かず、要求されていれば ``scf_*`` の列がその失敗を示します。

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
最小値が負なら、その計算はそのチャネルの不安定性を越えています。このとき最大値は
物理的なピークではなく、 ``scan`` はチャネルごとに一つ ``instability`` の警告を
付けます。メッセージは最小値の q を示します。判定は ``min < 0`` の厳密な比較で、
``chi_peak`` の ``note`` と同じ規則であり、許容誤差はありません。そのため恒等的に
ゼロのチャネル（空のバンドや満ちたバンド）は、-1e-16 のような丸め誤差の値で
警告を出すことがあります。

入力ファイルのない計算
----------------------

入力ファイルのない計算のディレクトリは、 ``discover_run`` が出力ファイルから
開きます。そのような行は、入力を必要としない列 ``scf_*``\ 、 ``energy_total``\ 、
``ncond``\ 、 ``mu`` だけを読みます。 ``mode`` とパラメータは空になります。
パラメータとそれ以外の要求された組み込みの列を一つの ``needs_input`` の情報が
挙げます。カスタム観測量は呼ばれます。

strict モード
-------------

``strict=True`` を指定すると、 ``scan`` は、問題としては error か warning に
なるはずの最初の例外を、記録せずに送出します。送出されるのは元の例外オブジェクト
（たとえば読み込み関数の ``MissingOutputError``\ ）です。対象は、読み込み関数や
カスタム観測量の ``ResultsError`` または ``ValueError``\ 、および開けなかった対象の
``ResultsError`` または ``OSError`` です。例外から生じない問題は送出されません:
型の合わない値、 ``not_converged`` と ``instability`` の警告、 ``unavailable``\ 、
すべての info です。

制限
----

- **ゼロに近い秩序ベクトル。** 秩序変数の読み込みは、最大の振幅が 1e-10（絶対的な
  下限）以下のとき秩序ベクトルを報告しません（None）。丸め誤差の範囲でゼロの
  モーメントは、ちょうどこの下限付近にあることがあります。たとえば電荷秩序の
  テスト計算の一つでは、最大のスピン振幅がある numpy と BLAS では約 6e-11、
  別の組み合わせでは約 5e-10 になり、 ``m_ordering_q`` が一方の環境では None、
  もう一方では ``(0.0, 0.0, 0.0)`` になります。 ``m_ordering_q`` は ``m_uniform``
  や ``mean_local_moment`` と合わせて読んでください。電荷秩序のない状態の
  ``charge_order_q`` についても同様です。
- ``order_options`` は表全体で一つです。
- ``legacy=True`` は、それを受け取るすべての読み込み関数に渡されます。
