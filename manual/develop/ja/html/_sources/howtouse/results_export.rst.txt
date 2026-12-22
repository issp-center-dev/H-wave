.. _results_export:

*****************************************
計算結果を配列とメタデータで書き出す
*****************************************

``hwave.results.export`` は、一つの計算の結果を自己記述的なデータセットとして
新しいディレクトリに書き出します。 ``metadata.json`` ファイル、 ``arrays.npz``
の配列（求めに応じて NetCDF ファイル ``arrays.nc`` にも）、そして入力ファイルの
コピーです。データセットは版のある書式 ``hwave-results-export`` 第 1 版に従い、
この書式をこのページで説明するので、他のプログラムも **H-wave なしで** 読めます。
``arrays.npz`` には numpy と ``json`` モジュール、 ``arrays.nc`` には xarray が
あれば十分です。H-wave で計画中の MCP（Model Context Protocol）のツールも、
この書式で結果を受け渡します。
``hwave.results.export_scan`` は多数の計算の表（ ``hwave.results.scan`` の結果）を
同じ書式で、内容 ``"scan"`` として書き出します（ :ref:`results_export_scan` を
参照）。

このページの前半は使い方、後半の `書式の仕様`_ は第 1 版の仕様です。

.. contents::
   :local:
   :depth: 2

はじめに
========

UHFk のチュートリアル（ ``docs/tutorial/Hubbard/UHFk``\ ）のディレクトリで
``hwave input.toml`` を実行したあと:

.. code-block:: python

   import json
   from pathlib import Path
   import numpy as np
   import hwave.results as hr

   out = hr.export("input.toml", "export")     # 新しいディレクトリ "export"

   meta = json.loads(Path(out, "metadata.json").read_text(encoding="utf-8"))
   arrays = np.load(out / "arrays.npz")
   print(list(meta["entries"]))   # ['energy', 'scf_status', 'bands', 'uhfk_green', 'uhfk_order']
   print(meta["entries"]["energy"]["fields"]["total"])     # -2.26618176354...
   print(arrays["uhfk_order__charge"])     # [1.99 0.01 0.01 1.99]: 電荷秩序
   print(meta["arrays"]["uhfk_order__charge"]["units"])    # electrons

``export`` は新しいディレクトリのパスを返します。書き出しの各\ *エントリ*\ は
``hwave.results`` の一つの読み込み関数の結果です（ここでは ``read_energy``\ 、
``read_scf_status``\ 、 ``read_bands``\ 、 ``read_uhfk_green``\ 、
``read_uhfk_order_parameters``\ ）。配列は ``<entry>__<field>`` という名前で
保存され、 ``meta["arrays"][name]`` がその次元、単位、dtype、形、SHA-256
ダイジェストを与えます。

書き出しの中身
==============

.. code-block:: text

   export/
     metadata.json      すべてのスカラー、単位、次元名、元ファイルのパス、オプション
     arrays.npz         すべての配列（常に書かれ、numpy だけで読める）
     arrays.nc          同じ配列の NetCDF-4 版（fmt="netcdf" のときだけ）
     input/             入力 TOML と相互作用ファイルのコピー
       toml__input.toml.copy
       geometry__geom.dat
       transfer__transfer.dat
       ...

- ``metadata.json`` は最後に書かれます。 **書き出しが完全なのは、その
  ``metadata.json`` が存在し、解析できるときだけです**\ （ `書き出し先と一時ディレクトリ`_
  を参照）。
- ``arrays.npz`` は書き出したすべての配列を持ち、 ``np.load`` で読めます。
  メンバーは普通の ``.npy`` ファイルです（pickle されたオブジェクトはありません）。
- ``arrays.nc`` は ``fmt="netcdf"`` のとき ``arrays.npz`` に\ **加えて**\ 書かれます。
  同じ配列を持つので、使うディスク容量は 2 倍になります。必要なエントリだけを
  書き出すには ``include=`` を使ってください。
- ``input/`` は入力 TOML ファイルと ``[file.input.interaction]`` のファイルの
  コピーを持ちます。これは\ **保存用のスナップショット**\ で、そのままでは
  実行できません。TOML ファイルは ``toml__<名前>.toml.copy`` としてコピーされ
  （ ``find_runs`` が書き出しを計算と取り違えないように）、コピーには新しい名前が
  付きます。 ``[file.input]`` の開始ファイル（ ``initial``\ 、 ``onebodyg``\ 、
  ``geometry_uhf``\ 、 ``trans_mod``\ 、 ``green_init``\ 、 ``chi0q_init`` など）は
  名前が記録されるだけで\ **コピーされません**\ （大きくなりうるため）。
  `入力の記録`_ を参照してください。

NetCDF のための追加パッケージ
=============================

``fmt="npz"``\ （既定）は H-wave 自身の依存パッケージ以外を必要としません。
``fmt="netcdf"`` には追加パッケージ群（extra） ``export`` が必要です:

.. code-block:: bash

   pip install "hwave[export]"

この extra は ``arrays.nc`` を書く h5netcdf と h5py、それを読み戻す xarray と
pandas を入れます。NetCDF の書き出しを始める前に、 ``export`` は四つのパッケージと
その版を（インポートせずに）調べ、足りないものや対応外のものをすべて挙げた一つの
``ImportError`` を、それらを入れるコマンドとともに送出します。対応する版の範囲は
`追加パッケージの版`_ にあります。

H-wave のソースから入れる場合は ``pip install -e ".[export]"``\ 、Poetry なら
``poetry install -E export`` で extra を入れます。

引数
====

.. code-block:: python

   hr.export(target, dest, *, fmt="npz", include=None, copy_inputs=True,
             deterministic=False, legacy=False, with_vectors=False,
             order_options=None, point_group=None, lattice_tol=None,
             base_dir=None, input_file=None, strict=False)

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - 引数
     - 意味
   * - ``target``
     - 計算: ``Run``\ 、その入力 TOML ファイルのパス
       （ ``open_run(target, base_dir=base_dir)`` で開きます）、またはその
       ディレクトリ（ ``discover_run(target, input_file=input_file,
       base_dir=base_dir)`` で開きます）。それ以外のファイルは ``ValueError``\ 、
       リンク切れのシンボリックリンクと、 ``input_file`` とともに与えた存在しない
       パスは ``FileNotFoundError`` です。入力ファイルなしで開いた計算では
       ``energy`` と、 ``scf_status`` ファイルがあれば ``scf_status`` だけを
       書き出します。
   * - ``dest``
     - 新しいディレクトリ。\ **存在してはいけません**\ 。どんな種類でも既存のパス
       （空のディレクトリ、ファイル、シンボリックリンク、リンク切れのシンボリック
       リンク）は ``FileExistsError`` になり、上書きのオプションはありません。
       親は既存のディレクトリでなければなりません（そうでなければ
       ``FileNotFoundError``\ ）。
   * - ``fmt``
     - ``"npz"`` または ``"netcdf"``\ （ ``arrays.npz`` と ``arrays.nc``\ ）。
   * - ``include``
     - ``None``\ （該当するすべてのエントリ）またはエントリ名（ `エントリ`_ ）の
       反復可能オブジェクト。文字列そのものは拒否され（ ``TypeError``\ ）、未知の名前や
       重複は ``ValueError`` です。エントリは常にレジストリの順に書かれます。
   * - ``copy_inputs``
     - ``True``: 入力ファイルを ``input/`` にコピーします。 ``False``: ハッシュだけを
       取ります（大きさと SHA-256 を記録し、 ``input/`` は作りません）。
   * - ``deterministic``
     - ``True``: 時刻と環境を省き、書き出しをバイト単位で比べられるようにします
       （ `決定性`_ ）。
   * - ``legacy``
     - これを取る読み込み関数に渡します。古い版の H-wave が書いた出力を、
       ``legacy_notes`` に挙げた仮定のもとで読みます。
   * - ``with_vectors``
     - ``read_uhfr_eigen``\ 、 ``read_bands``\ 、 ``read_pairing_gap`` に渡します。
       固有ベクトルも書き出します（大きくなります）。
   * - ``order_options``
     - ``hr.ORDER_OPTION_KEYS`` のキーを持つマッピング: ``site_positions``\ （有限の
       実数、形 ``(n, 3)``\ ）、 ``site_of_orbital``\ （0 以上の整数の 1 次元配列）、
       ``lattice_shape``\ （三つの正の整数のリスト、タプルまたは 1 次元配列。
       長さが違えば ``ValueError``\ ）、 ``order_floor``\ （0 以上の有限の実数。
       :doc:`results_scan` を参照）。 ``bool`` は数として認めません。
       ``uhfr_order`` は ``site_positions``\ 、 ``lattice_shape``\ 、 ``order_floor``
       を、 ``uhfk_order`` は ``site_of_orbital``\ 、 ``site_positions``\ 、
       ``order_floor`` を使います。予定したどのエントリ
       （該当し、含めるもの）も使わないキーは ``options.order_options_ignored`` に
       記録され、 ``UserWarning`` が出ます。使うエントリの読み込み関数がそのあと
       拒否したキーは「使われない」には入りません。
   * - ``point_group``
     - ``"C4v"`` または ``"C6v"``\ （ ``hr.POINT_GROUPS``\ ）: ``hwave_sc`` の計算で
       ``gap_symmetry`` も書き出します。 ``include`` に ``"gap_symmetry"`` を入れる
       ときは必須です。 ``[eliashberg]`` の表のない計算では何も増えず、警告も
       出ません。
   * - ``lattice_tol``
     - ``gap_symmetry`` に渡します。 ``point_group`` と一緒にだけ指定できます。
       指定しなければ読み込み関数の既定値（ ``1e-6``\ ）が使われ、
       ``options.lattice_tol_effective`` に記録されます。
   * - ``base_dir``\ 、 ``input_file``
     - ``open_run`` / ``discover_run`` に渡します。 ``Run`` とは一緒に使えません
       （それ自身の値で開かれています）。 ``input_file`` はディレクトリとだけ
       使えます。 ``options.base_dir`` は引数を、
       ``entries[...].reader_args.base_dir`` は読み込み関数が使った基準
       ディレクトリ（引数で決めたときは計算のルート。 ``base_dir=`` で開いた
       ``Run`` でも同じ。そうでなければ ``null``\ ）を記録します。
   * - ``strict``
     - ``False``: 読み込み関数が拒否したエントリは飛ばして記録します。 ``True``:
       読み込み関数のエラーを送出します（ `エラーと警告`_ ）。拒否は計算によって
       起こりうる（格子に合わない ``order_options`` など）ので、すべてのエントリが
       必要なら ``strict=True`` を渡すか、 ``metadata["skipped"]`` を確かめて
       ください。

すべての引数は計算を開く前に検査されます。値が不正なら ``ValueError`` または
``TypeError``\ 、 ``dest`` については ``FileExistsError`` または
``FileNotFoundError``\ 、extra については ``ImportError`` です。そのとき何も
読み書きしません。

H-wave なしで書き出しを読む
===========================

numpy と json で
----------------

超伝導のチュートリアル（ ``docs/tutorial/Hubbard/SC``\ 、ここでは 8×8 の
メッシュ: ``CellShape = [8, 8, 1]``\ 、 ``Nmat = 64``\ ）のディレクトリで
``hwave input.toml``\ 、 ``hwave_sc input.toml``\ 、
``hr.export("input.toml", "export", fmt="netcdf")`` を実行したあと:

.. code-block:: python

   import json
   import numpy as np

   with open("export/metadata.json", encoding="utf-8") as f:
       meta = json.load(f)
   assert meta["format"] == "hwave-results-export" and meta["format_version"] == 1

   arrays = np.load("export/arrays.npz")
   name = "spin_charge__chi_s_total"
   info = meta["arrays"][name]
   print(info["dims"], info["units"])
   # ['spin_charge__dim_freq', 'spin_charge__dim_q'] inverse_energy_per_cell

   chi = arrays[name]                                    # complex128, [freq, q]
   fields = meta["entries"]["spin_charge"]["fields"]
   static = fields["freq_static_position"]               # iw = 0 の位置
   q = arrays["spin_charge__q_fractional"]               # [q, basis]
   i = np.argmax(chi[static].real)
   print(q[i], chi[static, i].real)                      # [-0.5 0. 0.] 3.63008476...

``arrays.npz`` ではどの配列も dtype を保ちます（複素数は複素数、bool は bool、
整数は幅もそのまま）。配列の次元名は
``meta["arrays"][name]["dims"]``\ 、それに付随するスカラー（ここでは静的な
振動数の位置）は ``meta["entries"][entry]["fields"]`` にあります。

xarray で
---------

.. code-block:: python

   import xarray as xr

   ds = xr.open_dataset("export/arrays.nc", engine="h5netcdf")

   # 複素数の配列は二つの実数の変数として保存されている
   name = "spin_charge__chi_s_total"
   chi = ds[name + "__real"] + 1j * ds[name + "__imag"]
   print(chi.dims, ds[name + "__real"].attrs["units"])

   # 松原の添字で選ぶ: 振動数の次元のインデックスにする
   chi = chi.swap_dims({"spin_charge__dim_freq": "spin_charge__freq_matsubara"})
   static = chi.sel(spin_charge__freq_matsubara=0)
   i = int(static.real.argmax("spin_charge__dim_q"))
   # q_fractional の次元は [q, basis]: データセットから取る
   print(ds["spin_charge__q_fractional"][i].values, float(static[i].real))

   # ファイルのすべての複素数の配列を組み立て直す
   pairs = {v.attrs["complex_name"] for v in ds.data_vars.values() if "complex_name" in v.attrs}
   values = {n: ds[n + "__real"] + 1j * ds[n + "__imag"] for n in sorted(pairs)}
   ds.close()

軸（ ``freq_matsubara``\ 、 ``q_fractional``\ 、 ``k_cart`` など）は\ *インデックスでない*
座標です。次元に対して ``.sel`` を使うには、まず ``swap_dims``\ （1 次元の座標）
または ``set_index`` が必要です。 ``q_fractional`` ``[q, basis]`` のような 2 次元の
座標はインデックスにできないので、位置を numpy で求めて ``.isel`` を使って
ください。このような 2 次元の座標はデータセットの座標ですが、その次元の一つを
持たないデータ配列の座標ではありません（ ``q_fractional`` ``[q, basis]`` は
``chi_s_total`` ``[freq, q]`` の座標ではない）。 ``ds`` から取ってください。
bool の配列は bool として戻ります（属性 ``dtype = "bool"`` を付けた int8
として保存されています）。保存されたとおりの値（int8 の 0 と 1、座標も普通の
変数として）を見るには ``xr.open_dataset(..., decode_cf=False)`` で開きます。

.. _results_export_scan:

スキャン表
==========

``export_scan`` は ``ScanTable``\ （ ``scan`` の結果。 :doc:`results_scan` を
参照）を同じ書式のデータセットとして、 ``content = "scan"`` で書き出します。
``metadata.json``\ 、 ``arrays.npz``\ 、 ``fmt="netcdf"`` なら ``arrays.nc`` です。
書き出すのは表だけで、計算の出力ファイルを読み直すことも、入力ファイルを
コピーすることもありません。

.. code-block:: python

   import hwave.results as hr

   table = hr.scan(hr.find_runs("runs"), params=["T"],
                   observables=["lambda", "chi_s_max", "chi_s_min_static"])
   out = hr.export_scan(table, "scan_export")

export_scan の引数
------------------

.. code-block:: python

   hr.export_scan(table, dest, *, fmt="npz", deterministic=False, units=None)

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - 引数
     - 意味
   * - ``table``
     - ``ScanTable``\ 。それ以外は ``TypeError`` です。
       ``table.meta["builtin_columns"]`` が、異なる列名のタプルで、それぞれが
       組み込みの観測量で列の型が組み込みの型と同じ、という条件を満たさなければ
       ``ValueError`` です。
   * - ``dest``
     - 新しいディレクトリ。 ``export`` と同じく、存在してはならず
       （ ``FileExistsError``\ ）、親はディレクトリでなければなりません
       （ ``FileNotFoundError``\ ）。
   * - ``fmt``
     - ``"npz"`` または ``"netcdf"``\ 。 ``"netcdf"`` には extra ``export`` が
       必要です（ `NetCDF のための追加パッケージ`_ ）。
   * - ``deterministic``
     - ``True``\ : 時刻と環境を書きません（ `決定性`_ ）。一つの表を
       ``/tmp/a/out`` と ``/tmp/b/out`` に書き出すと、 ``metadata.json`` と
       ``arrays.npz`` は同一になります。
   * - ``units``
     - ``None``\ 、または列名から `単位`_ の単位キー（単位を消すときは
       ``None``\ ）への対応。単位を取るのは ``int``\ 、 ``float``\ 、 ``q`` の
       列だけで、 ``q`` の列は ``reciprocal_fractional`` か ``inverse_length``
       だけを取ります。列でない名前、語彙にない単位、別の型の列は
       ``ValueError``\ 、対応（mapping）でない値は ``TypeError`` です。

何かを作る前にすべての引数を調べ、最初のファイルを書く前にメタデータのすべての
値を変換します。どのエラーでも何も残さず、エラーをそのまま送出します。
``export_scan`` は警告を出しません。一時ディレクトリに書いて名前を変える
手順は計算の書き出しと同じです（ `書き出し先と一時ディレクトリ`_ ）。

スキャンの列
------------

各列は、その型（ ``table.types[name]``\ ）に応じて配列か、メタデータの値の
リストになります:

.. list-table::
   :header-rows: 1
   :widths: 18 37 45

   * - 型
     - 保存のしかた
     - 欠けたセル
   * - ``float``
     - ``scan__<part>``\ 、float64 ``[row]``
     - NaN。表の NaN の値も NaN なので、二つは区別できません（表自身も
       区別できません）。
   * - ``int``\ （すべての値が int64 に収まる）
     - ``scan__<part>``\ 、int64 ``[row]`` と、マスク
       ``scan__<part>__missing``\ 、bool ``[row]``\ （常に書かれる）
     - 配列では 0、マスクでは True。
   * - ``int``\ （int64 に収まらない値がある）
     - メタデータ: ``scan.columns[i].values``
     - ``null``\ 。その列の存在する値は\ **すべて**\ 、int64 に収まる値も含めて
       ``{"integer": "<符号を含む 10 進の数字>"}`` と書かれ、記録の ``note`` が
       そう告げます。
   * - ``bool``
     - ``scan__<part>``\ 、bool ``[row]`` と、そのマスク
       ``scan__<part>__missing``
     - 配列では False、マスクでは True。
   * - ``q``
     - ``scan__<part>``\ 、float64 ``[row, basis]``
     - NaN の行。
   * - ``str``\ 、 ``object``
     - メタデータ: ``scan.columns[i].values``
     - ``null``\ 。

マスクがあるのは ``int`` と ``bool`` の列だけです。 ``float`` と ``q`` の列は
欠けたセルを NaN で示します。

メタデータの値は、各セルを次のように変換したあと、JSON の規則
（ `JSON の値と上限`_ ）で書きます。 ``datetime`` は
``{"isoformat": "...", "type": "datetime"}``\ 、 ``date`` と ``time`` は
``"type": "date"`` または ``"time"`` の同じ形、タプルは要素ごとに変換した
リスト、int64 に収まらない整数は ``{"integer": "<数字>"}`` です。この変換は
列のセルにだけ適用します。 ``scan.meta`` は一般の JSON の規則に従い、大きな
整数も JSON の数のままです。

すべての配列の行 ``i`` は、表、 ``values`` のリスト、 ``scan.row_paths`` の
行 ``i`` です。行の座標はありません。

スキャンの配列の名前
--------------------

配列は ``scan__<part>``\ （マスクは ``scan__<part>__missing``\ ）、次元は
``scan__dim_row`` と、 ``q`` の列があるときだけ ``scan__dim_basis`` です。
``<part>`` は列名を名前の部分にしたもので、小文字にし、 ``[a-z0-9]`` 以外の
文字の並びをそれぞれ一つの ``_`` にし、先頭と末尾の ``_`` を除きます（何も
残らなければ ``x``\ ）。 ``dim_`` で始まる部分には接頭辞 ``x_`` を付け、
``real``\ 、 ``imag``\ 、 ``missing`` には ``_2`` を付け、前の列が使った部分には
``_2``\ 、 ``_3``\ 、…（空いている最初の番号）を付けます。そのため部分は前の
列に依存します。配列の名前は組み立てず、 ``scan.columns`` の記録を ``name`` で
選び、その ``array`` の欄（マスクは ``missing_array``\ ）を読んでください。
``column_original`` は、列名が部分と違うとき（ ``T`` → ``t``\ ）は
列名、同じなら ``null`` です。

スキャンの単位
--------------

``table.meta["builtin_columns"]`` にある列（ ``scan`` が組み込みの観測量で
読んだ列）は、その観測量の単位を ``units_source = "builtin"`` で持ちます。
``units=`` は ``int``\ 、 ``float``\ 、 ``q`` のどの列の単位も設定または消去
します（ ``units_source = "argument"``\ ）。それ以外の列、つまり独自の列、
パラメータ、手で作った表（ ``builtin_columns`` がない）のすべての列では、
``units`` と ``units_source`` は ``null`` です。組み込みの単位:

.. _results_export_scan_units:

.. list-table::
   :header-rows: 1
   :widths: 32 38 30

   * - 列
     - 単位
     - q の範囲
   * - ``scf_status``
     - なし
     -
   * - ``scf_converged``
     - なし
     -
   * - ``scf_residual``
     - ``dimensionless``
     -
   * - ``scf_iterations``
     - ``dimensionless``
     -
   * - ``energy_total``
     - ``energy``
     -
   * - ``ncond``
     - ``electrons``
     -
   * - ``mu``
     - ``energy``
     -
   * - ``m_uniform``
     - ``hbar``
     -
   * - ``m_staggered``
     - ``hbar``
     -
   * - ``m_ordering_q``
     - ``reciprocal_fractional``
     - ``(-1/2, 1/2]``
   * - ``mean_local_moment``
     - ``hbar``
     -
   * - ``charge_order``
     - ``electrons``
     -
   * - ``charge_order_q``
     - ``reciprocal_fractional``
     - ``(-1/2, 1/2]``
   * - ``lambda``
     - ``dimensionless``
     -
   * - ``chi_s_max``
     - ``inverse_energy_per_cell``
     -
   * - ``chi_s_max_q``
     - ``reciprocal_fractional``
     - ``[-1/2, 1/2)``
   * - ``chi_s_min_static``
     - ``inverse_energy_per_cell``
     -
   * - ``chi_c_max``
     - ``inverse_energy_per_cell``
     -
   * - ``chi_c_max_q``
     - ``reciprocal_fractional``
     - ``[-1/2, 1/2)``
   * - ``chi_c_min_static``
     - ``inverse_energy_per_cell``
     -
   * - ``gap_symmetry``
     - なし
     -
   * - ``gap_symmetry_weight``
     - ``dimensionless``
     -

``q`` の列の範囲（ ``q_range``\ ）は、単位が ``reciprocal_fractional`` のままの
ときだけ記録されます。 ``units=`` で ``inverse_length`` にすると消えます。
マスクの単位は ``dimensionless`` です。単位のない列は、列と配列の記録で
``units: null`` となり、その NetCDF 変数には ``units`` 属性がありません。

metadata.json の scan ブロック
------------------------------

スキャンの書き出しの最上位のキーは次の順です: ``format``\ 、
``format_version``\ 、 ``content``\ （ ``"scan"``\ ）、 ``reader_version``\ 、
``hwave_version``\ 、 ``created``\ 、 ``deterministic``\ 、 ``options``
（ ``fmt`` と ``units``\ 。引数を JSON の規則で書いたもの、または ``null``\ ）、
``paths``\ 、 ``files``\ 、 ``conventions``\ 、 ``scan``\ 、 ``arrays``\ 、
``truncation_notes``\ 、 ``environment``\ 。 ``files``\ 、 ``arrays``\ 、
``truncation_notes``\ 、 ``environment`` は計算の書き出しと同じです。
``conventions`` は ``units``\ 、 ``names``\ 、 ``bool_netcdf``\ 、 ``roles``\ 、
``missing``\ 、 ``paths``\ 、 ``json`` を持ち、この節の規則を文で述べます。

``scan`` は次のキーをこの順に持ちます:

- ``rows``\ : 行の数。
- ``row_path_column``\ : 表に ``path`` という名前の ``str`` の列があれば
  （ ``scan`` の表には必ずあります） ``"path"``\ 、なければ ``null``\ 。
- ``row_paths``\ : 行ごとに、 ``path`` のセルが絶対パスならそのパスマップの
  キー。欠けたセル、相対的な文字列で与えたパス（開けなかった対象は与えた
  文字列のままです）、パスの列のない表では ``null``\ 。
- ``builtin_columns``\ : ``table.meta["builtin_columns"]`` をリストにしたもの
  （なければ ``[]``\ ）。
- ``columns``\ : 列ごとに一つの記録を表の順に並べたもの。キーはちょうど次の
  とおりで、この順です: ``name``\ 、 ``type``\ 、 ``part``\ 、
  ``column_original``\ 、 ``storage``\ （ ``"array"`` または ``"metadata"``\ ）、
  ``array`` と ``missing_array``\ （配列名または ``null``\ ）、 ``units``\ 、
  ``units_source``\ （ ``"builtin"``\ 、 ``"argument"``\ 、 ``null``\ ）、
  ``q_range``\ （文字列または ``null``\ ）、 ``values``\ （メタデータに保存する
  ときはリスト、そうでなければ ``null``\ ）、 ``undefined_rows``\ （観測量が
  その計算に当てはまらない行、 ``table.undefined[name]``\ 。なければ
  ``[]``\ ）、 ``note``\ （文字列または ``null``\ ）。
- ``problems``\ : ``table.problems``\ 。それぞれキー ``row``\ 、 ``column``\ 、
  ``columns``\ 、 ``kind``\ 、 ``severity``\ 、 ``message``\ 、 ``exception`` を
  この順に持ちます。
- ``meta``\ : ``table.meta`` を JSON の規則で書いたもの。パスの値はパスマップの
  キーになります。

``scan`` のリストは要素ごとに組み立てるので、JSON の規則のリストの上限は要素に
かかり、リストそのものにはかかりません。大きさの上限に合わせて置き換えられる
のは ``scan.meta`` だけです（エラーのヒントは "export fewer rows or
columns"）。

``arrays`` の記録は ``entry = "scan"`` で、 ``role`` は ``"data"`` か
``"mask"`` です。 ``metadata.json`` では、マスクは
``scan.columns[*].missing_array`` で列に結び付けられ、 ``arrays`` の記録には
``mask_of`` がありません。 ``mask_of`` は NetCDF の変数の属性だけです:
``arrays.nc`` ではマスクは int8 の変数で、属性 ``dtype = "bool"`` と
``mask_of``\ （マスクする配列の名前、例 ``scan__nmat``\ ）を持ちます。座標は
ありません。

スキャンのパス
--------------

スキャンには根のディレクトリがありません。 ``paths.source_root`` と
``paths.source_root_absolute`` は ``null`` です。 ``paths.files`` は、絶対パスの
行のパスと ``table.meta`` のパスのすべてを（パスマップのキー、つまり字句的に
正規化した絶対 POSIX パス。シンボリックリンクは解決しない）、
``{"export_relative": <書き出し先ディレクトリからの相対パス。別のドライブでは
null>, "outside_root": null}`` に対応させます。相対パスは、計算の場合と同じく、
書き出し先ディレクトリの実際の位置から始まります。

スキャンの書き出しにないもの
----------------------------

計算の書き出しと比べると、スキャンの書き出しには ``input/`` ディレクトリが
なく（何もコピーもハッシュもしない）、 ``inventory_schema_version``\ 、
``source``\ 、 ``entries``\ 、
``skipped``\ 、 ``not_exported``\ 、 ``inputs``\ 、 ``changed_during_export``\ 、
``inventory`` のキーもありません。値は表だけから来ます。各計算の配列が必要なら、
計算ごとに ``export`` で書き出してください。

スキャンの書き出しを読む
------------------------

numpy と json で（ :doc:`results_plots` の計算例の ``scan`` の書き出し）:

.. code-block:: python

   import json
   import numpy as np

   with open("analysis/scan/metadata.json", encoding="utf-8") as f:
       meta = json.load(f)
   assert meta["format"] == "hwave-results-export" and meta["content"] == "scan"
   arrays = np.load("analysis/scan/arrays.npz")
   columns = {c["name"]: c for c in meta["scan"]["columns"]}

   def column(name):
       """列の値: 配列（欠けたところはマスク）またはリスト。"""
       c = columns[name]
       if c["storage"] == "metadata":
           return c["values"]                 # 欠けたところは None
       values = arrays[c["array"]]
       if c["missing_array"] is not None:     # int と bool の列
           return np.ma.masked_array(values, mask=arrays[c["missing_array"]])
       return values                          # float と q: 欠けたところは NaN

   print(column("T"), column("lambda"))   # [0.25 0.3  0.35] [0.2237677  0.17493452 0.13987165]
   print(column("gap_symmetry"))          # ['B1', 'B1', 'B1']
   print(columns["chi_s_max"]["units"])   # inverse_energy_per_cell

xarray で（ ``fmt="netcdf"`` の書き出しから）:

.. code-block:: python

   import xarray as xr

   # params=["T", "Nmat"] でスキャンし（scan__nmat のため）、
   # export_scan(table, "scan_export", fmt="netcdf") で書き出した表を仮定
   ds = xr.open_dataset("scan_export/arrays.nc", engine="h5netcdf")
   lam = ds["scan__lambda"]                    # 次元 scan__dim_row
   print(lam.values, lam.attrs["units"])       # dimensionless
   # int の列とそのマスク: 欠けたところは NaN
   nmat = ds["scan__nmat"].where(~ds["scan__nmat__missing"])
   ds.close()

書式の仕様
==========

この節は ``hwave-results-export`` 第 1 版の、内容 ``"run"``\ （一つの計算）の
仕様です。内容 ``"scan"`` の仕様は :ref:`results_export_scan` にあります。
読む側はまず ``format``\ 、 ``format_version``\ 、 ``content`` を
確かめてください。

ファイル
--------

- ``metadata.json``: UTF-8 の JSON。
  ``json.dumps(meta, indent=1, ensure_ascii=False, allow_nan=False)`` に改行を
  加えて書かれ、 ``NaN`` や ``Infinity`` のリテラルは決して含みません。
- ``arrays.npz``: ``.npy`` のメンバー ``<配列名>.npy`` からなる ZIP ファイル
  （無圧縮、ZIP64）で、pickle なしで書かれます。各メンバーの時刻は
  1980-01-01 00:00:00、モードは 0644 です。
- ``arrays.nc``\ （ ``fmt="netcdf"`` のときだけ）: NetCDF-4/HDF5。 `NetCDF の構成`_
  を参照してください。
- ``input/``: `入力の記録`_ を参照してください。

metadata.json の最上位
----------------------

キーは次の順に並びます:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - キー
     - 値
   * - ``format``\ 、 ``format_version``\ 、 ``content``
     - ``"hwave-results-export"``\ 、 ``1``\ 、 ``"run"``\ （スキャン表の
       書き出しでは ``"scan"`` で、キーは :ref:`results_export_scan` の
       とおりです）。
   * - ``reader_version``\ 、 ``inventory_schema_version``\ 、 ``hwave_version``
     - ``hwave.results`` の読み込み関数の版（ ``"1"``\ ）、埋め込んだ一覧の版
       （ ``1``\ ）、H-wave の版（書き出したコードの ``hwave.__version__``\ 。
       H-wave のほかの来歴の記録と同じ）。
   * - ``created``\ 、 ``deterministic``
     - 書き出しの UTC 時刻（ISO 8601、秒まで）。 ``deterministic`` のときは
       ``null``\ 。それとオプションそのもの。
   * - ``options``
     - ``fmt``\ 、 ``include``\ （レジストリ順のリストまたは ``null``\ ）、
       ``copy_inputs``\ 、 ``legacy``\ 、 ``with_vectors``\ 、 ``order_options``\ 、
       ``order_options_ignored``\ （整列済み）、 ``point_group``\ 、
       ``lattice_tol``\ 、 ``lattice_tol_effective``\ （点群がなければ ``null``\ ）、
       ``strict``\ 、 ``base_dir``\ （引数をパス対応表のキーで、または ``null``\ ）。
   * - ``source``
     - 計算の ``input_path``\ （パス対応表のキーまたは ``null``\ ）、 ``mode``\ 、
       ``spin_orbital``\ 、 ``config_source``\ 、 ``base_dir_source``\ 。
   * - ``paths``
     - パス対応表（ `パス`_ ）。
   * - ``files``
     - ``{"arrays.npz": {"members": n}}``\ 、NetCDF があれば加えて
       ``"arrays.nc": {"variables": n, "dimensions": m, "writer":
       "h5netcdf"}``\ 。 ``n`` は 0 のこともあります。
   * - ``conventions``
     - このページの規則を繰り返す文章: ``units``\ （単位の語彙、 `単位`_ ）、
       ``names``\ 、 ``complex_netcdf``\ 、 ``bool_netcdf``\ 、 ``paths``\ 、
       ``json``\ 。
   * - ``entries``
     - 書き出した各エントリのオブジェクト。レジストリの順（下記）。
   * - ``arrays``
     - 各配列のオブジェクト。書いた順（下記）。
   * - ``skipped``
     - 読み込み関数が拒否したエントリ:
       ``{"entry", "output_keys", "error", "message"}``\ （ ``error`` は例外の
       クラス名）。エントリが必ず要るときは、これを確かめるか ``strict=True`` で
       書き出してください。
   * - ``not_exported``
     - 書き出さなかったものとその理由: ``{"kind", "name", "reason"}``\ 。
       ``kind`` は ``"entry"``\ （ ``"not included"``\ 、 ``"needs the input
       file"``\ ）、 ``"output_key"``\ （どのエントリも読まない出力、
       `書き出さない出力`_ 。入力ファイルがあるときだけエントリが読む出力は
       ``"needs the input file"``\ ）、または ``"input"``\ （ ``"the run was opened
       without its input file"``\ ）。計算に該当しないエントリは挙げません。
   * - ``inputs``
     - 入力の記録（ `入力の記録`_ ）。
   * - ``changed_during_export``
     - 書き出しの間に変わった元ファイル（ `元ファイルの変化`_ ）。
   * - ``truncation_notes``
     - JSON の規則の上限で短くした値のすべて（ `JSON の値と上限`_ ）。なければ
       ``[]``\ 。
   * - ``inventory``
     - 計算の一覧（ ``hr.inventory(run).to_dict()``\ 、書式
       ``hwave-results-inventory`` 第 1 版）を\ **そのまま**\ 。独自のパスの規則
       （ ``path_base`` からの相対パス、その外は絶対パス）と、有限でない数の独自の
       文字列（ ``"nan"``\ 、 ``"inf"``\ ）を持ちます。このページの JSON の規則と
       上限はこれには適用しません。
   * - ``environment``
     - ``{"python", "numpy"}``\ 、 ``fmt="netcdf"`` では加えて ``"h5netcdf"`` と
       ``"h5py"``\ （ ``arrays.nc`` を書いた版。npz の書き出しには決して
       含まれません）。 ``deterministic`` のときは ``null``\ 。

``entries[<entry>]`` のキーは ``reader``\ （呼んだ公開関数）、 ``reader_args``
（渡したキーワード引数と、読み込み関数が使った基準ディレクトリ ``base_dir`` を
パス対応表のキーまたは ``null`` で）、 ``output_keys``\ （エントリが読む計算の
出力キー）、 ``sources``\ （読み込み関数が実際に読んだファイル、パス対応表の
キーで。出力でないファイル、例えば ``uhfk_order`` の Geometry ファイルや、
``bands`` の energy ファイル、 ``uhfr_order`` と ``uhfk_order`` の ``order_floor``
の既定値を決める収束の記録のように、ほかのエントリのファイルも含みえます）、 ``arrays``\ （その配列の名前）、
``fields``\ （スカラーの結果）、 ``units``\ （単位のあるフィールドの
``{field: 単位キー}``\ ）、 ``notes``\ （書き出しと読み込み関数からの自由な文章。
配列がない理由など）、 ``legacy_notes``\ 、 ``provenance``\ （スピン軌道
アーカイブの来歴の記録、または ``null``\ ）、 ``meta``\ （読み込み関数自身の
``meta`` を JSON の規則で。 ``homo_lumo_note`` のような独自の注記を持つことが
あり、それは ``notes`` には写しません）です。

``arrays[<name>]`` のキーは ``entry``\ 、 ``field``\ 、 ``component`` と
``component_original``\ （名前に動的な成分がなければ ``null``\ ）、 ``dims``
（次元の完全な名前）、 ``shape``\ 、 ``dtype``\ （numpy の ``dtype.str``\ 、例:
``"<c16"``\ ）、 ``units``\ （単位キー）、 ``role``\ （ ``"data"`` または
``"coordinate"``\ ）、 ``description``\ 、 ``sha256``\ （C 順で ``dtype`` の
バイト順の、配列の生のバッファ、つまり ``np.ascontiguousarray(a).tobytes()``
の。ヘッダを加える ``.npy`` のメンバーのものではありません）、
``netcdf``\ （ ``{"name": ...}``\ 、 ``{"real": ..., "imag": ...}``\ 、NetCDF が
なければ ``null``\ ）、 ``netcdf_coordinate``\ （ ``"variable"``\ 、 ``"file"``
または ``null``\ 、 `NetCDF の構成`_ ）です。

エントリ
--------

レジストリには 17 のエントリが次の順に並びます（ ``hr.EXPORT_ENTRIES``\ ）。
エントリは、計算のモードがそのモードの一つで（ ``hwave_sc`` のエントリは、入力に
``[eliashberg]`` の表があれば任意のモード）、その出力キーのどれかが書かれていれば
書き出されます。入力ファイルなしで開いた計算ではモードを問わず、 ``energy`` を
読み、 ``scf_status`` はその ``scf_status`` ファイルからだけ読み（他の状態の元は
入力を要する）、出力のある他のエントリは ``not_exported`` に
"needs the input file" として挙げます。

.. _results_export_entries:

.. list-table::
   :header-rows: 1
   :widths: 18 30 17 35

   * - エントリ
     - 読み込み関数（キーワード引数）
     - モード
     - 出力キー（どれか）
   * - ``energy``
     - ``read_energy``
     - UHFr、UHFk、FLEX。入力ファイルなしでも
     - ``energy``
   * - ``scf_status``
     - ``read_scf_status``
     - UHFr、UHFk、FLEX。入力ファイルなしでは ``scf_status`` からだけ
     - ``scf_status``\ 、 ``print_check``\ 、 ``energy``\ 、 ``green``\ 、
       ``sigma``\ 、 ``chiq_s``\ 、 ``chiq_c``\ 、 ``chi0q``\ 、 ``chiq``\ （FLEX では
       読み込み関数が読むとき。下記）、 ``longitudinal_bond``
   * - ``uhfr_eigen``
     - ``read_uhfr_eigen``\ （ ``with_vectors``\ ）
     - UHFr
     - ``eigen:sz-free``\ 、 ``eigen:spin-up``\ 、 ``eigen:spin-down``
   * - ``uhfr_green``
     - ``read_uhfr_green``
     - UHFr
     - ``green``
   * - ``uhfr_order``
     - ``read_uhfr_order_parameters``\ （ ``site_positions``\ 、
       ``lattice_shape``\ 、 ``order_floor``\ ）
     - UHFr
     - ``green``
   * - ``bands``
     - ``read_bands``\ （ ``with_vectors``\ 、 ``legacy``\ ）
     - UHFk
     - ``eigen``
   * - ``uhfk_green``
     - ``read_uhfk_green``\ （ ``legacy``\ ）
     - UHFk
     - ``green``
   * - ``uhfk_order``
     - ``read_uhfk_order_parameters``\ （ ``site_of_orbital``\ 、
       ``site_positions``\ 、 ``order_floor``\ 、 ``legacy``\ ）
     - UHFk
     - ``green``
   * - ``chi0q``
     - ``read_chi0q``\ （ ``legacy``\ ）
     - RPA、FLEX
     - ``chi0q``
   * - ``chiq``
     - ``read_chiq``\ （ ``legacy``\ ）
     - RPA。FLEX はスピン軌道モードのとき
     - ``chiq``
   * - ``spin_charge``
     - ``read_spin_charge``\ （ ``legacy``\ ）
     - RPA、FLEX
     - ``chiq``\ 。FLEX（スピン軌道でない）: ``chiq_s``\ 、 ``chiq_c``
   * - ``flex_green``
     - ``read_flex_green``\ （ ``legacy``\ ）
     - FLEX
     - ``green``
   * - ``flex_sigma``
     - ``read_flex_sigma``\ （ ``legacy``\ ）
     - FLEX
     - ``sigma``
   * - ``bond_archive``
     - ``read_bond_archive_summary``\ （ ``legacy``\ ）
     - FLEX
     - ``longitudinal_bond``
   * - ``pairing_eigenvalues``
     - ``read_pairing_eigenvalues``\ （ ``legacy``\ ）
     - 任意（ ``[eliashberg]`` があるとき）
     - ``eliashberg:eigenvalue``
   * - ``pairing_gap``
     - ``read_pairing_gap``\ （ ``legacy``\ 、 ``with_vectors``\ ）
     - 任意（ ``[eliashberg]`` があるとき）
     - ``eliashberg:gap``\ 、 ``eliashberg:gap_npz``\ 、 ``eliashberg:gap_dynamic``
   * - ``gap_symmetry``
     - ``gap_symmetry``\ （ ``point_group``\ 、 ``legacy``\ 、 ``lattice_tol``\ ）
     - ``pairing_gap`` と同じ。 ``point_group`` があるときだけ
     - ``pairing_gap`` と同じ

各エントリの配列とフィールド
----------------------------

各配列は ``<entry>__<field>`` として書かれます。以下では、フィールド、その次元
（接頭辞 ``<entry>__dim_`` を除く）、単位、H-wave が現在与える dtype を示します
（実際に書かれた dtype は ``arrays[name].dtype`` にあります）。「(c)」は座標
（ ``role`` が ``"coordinate"``\ ）を表します。読み込み関数が与えられない配列
（ファイルにない）は省かれ、その理由がエントリの ``notes`` に入ります。求めなかった
配列（ ``with_vectors``\ ）や計算に該当しない配列（SubShape のない計算の副格子の
配列）は注記なしに単に現れません。配列はどれも bool、int8〜int64、uint8〜uint64、
float32、float64、complex64、complex128 のいずれかで、 ``dtype`` のバイト順です。
フィールドは ``entries[<entry>].fields`` のスカラーまたは小さな構造で、その単位は
``entries[<entry>].units`` にあります。フィールドや ``meta`` の中の ndarray は
JSON の規則で書かれます。数値で 4096 要素以下なら入れ子のリスト、そうでなければ
``omitted_array`` の印です（切り詰めではないので ``truncation_notes`` には
挙げません）。

次元 ``basis`` は、単位が示すとおり、格子ベクトル **a**\ :sub:`i`
（ ``site_positions``\ 、 ``r_index``\ 、 ``delta_r``\ ）または逆格子ベクトル
**b**\ :sub:`i`\ （ ``q_*``\ 、 ``k_*``\ 、 ``q_frac``\ ）の軸の番号 *i* です。
``xyz`` はデカルト座標の軸です。

三つの配列の組は共通です:

FREQ（松原振動数の軸）
   ``freq_index`` int64 ``[freq]`` index（c。保存された添字 *n*\ 、[0, ``nmat``)、
   保存の順）。 ``freq_matsubara`` int64 ``[freq]`` index（c。松原の整数
   *m* = *n* − ``nmat`` // 2）。 ``freq_values`` float64 ``[freq]`` energy（c。
   各振動数の実数 ν または ω で、振動数はその *i* 倍。 ``chi0q_init`` から始めた
   RPA の計算では省かれ、
   注記 "frequency values unknown: run started from chi0q_init" が付きます）。
   フィールド ``freq_statistics``\ （ ``"boson"`` または ``"fermion"``\ ）、
   ``freq_nmat``\ 、 ``freq_T``\ （energy。不明なら ``null``\ ）、
   ``freq_static_position``\ （ボソンの軸での静的な振動数の位置。保存されて
   いないときとフェルミオンの軸では ``null``\ ）。

QGRID（運動量のメッシュ）
   ``q_index`` int64 ``[q, basis]`` index（c）。 ``q_fractional`` float64
   ``[q, basis]`` reciprocal_fractional（c、範囲 [−½, ½)）。 ``q_unit`` float64
   ``[basis, xyz]`` inverse_length（逆格子の各基本ベクトルに沿ったメッシュの
   デカルト座標での刻み ``b_i / N_i`` を行に、2π 込み。デカルト座標の q は
   ``q_index @ q_unit`` で、 ``q_fractional @ q_unit`` ではありません）。
   フィールド ``q_shape``\ 。

ORDER（スピンと電荷の秩序）
   ``site_of_orbital`` int64 ``[orb]`` index。 ``site_positions`` float64
   ``[site, basis]`` lattice_fractional（与えられたか分かるときだけ）。
   ``charge`` float64 ``[site]`` electrons。 ``spin`` float64 ``[site,
   spin_xyz]`` hbar。 ``moment`` float64 ``[site]`` hbar。 ``uniform`` float64
   ``[spin_xyz]`` hbar。 ``q_frac`` float64 ``[q_order, basis]``
   reciprocal_fractional（c、範囲 (−½, ½]。厳密な値は ``"p/q"`` の文字列として
   フィールド ``q_frac_exact`` に）。 ``spin_fourier`` complex128 ``[q_order,
   spin_xyz]`` hbar。 ``spin_amplitude`` float64 ``[q_order]`` hbar。
   ``charge_fourier`` complex128 ``[q_order]`` electrons。 ``charge_amplitude``
   float64 ``[q_order]`` electrons。 ``staggered`` complex128 ``[spin_xyz]``
   hbar。フィールド ``uniform_norm``\ 、 ``mean_local_moment``\ 、
   ``staggered_norm``\ （hbar）、 ``charge_order_amplitude``\ （electrons）、
   ``spin_ordering_vector``\ 、 ``charge_ordering_vector``\ （三つの ``"p/q"`` の
   文字列で、逆格子の基底での成分、 ``q_frac`` と同じく (−½, ½]。なければ
   ``null``\ ）、 ``q_frac_exact``\ 、 ``cell_shape``\ 、 ``lattice_shape``\ 、
   ``n_cell``\ 、 ``transverse_available``\ 、 ``units_text``\ （読み込み関数の
   単位の説明文）。

各エントリ:

``energy``
   配列なし。フィールド ``values``\ （energy ファイルの各行を ``[key, value]``
   の組で、ファイルの順に）、 ``total``\ 、 ``band``\ 、 ``free_total``\ 、
   ``free_band``\ 、 ``mu``\ （energy）、 ``ncond``\ （electrons）、 ``sz``\ 、
   ``sx``\ 、 ``sy``\ （hbar）、 ``solver``\ 。

``scf_status``
   配列なし。フィールド ``status``\ 、 ``converged``\ 、 ``residual`` と ``eps``
   （dimensionless。 ``residual`` は有限でないこともあります）、 ``iterations``\ 、
   ``iteration_max``\ 、 ``residual_definition``\ 、 ``source_kind``\ 、
   ``note``\ 。

``uhfr_eigen``
   ブロック ``b``\ （ ``sz-free``\ 、 ``spin-up``\ 、 ``spin-down``\ 。成分としては
   ``sz_free``\ 、 ``spin_up``\ 、 ``spin_down`` と書かれます）ごとに:
   ``energies__<b>`` float64 ``[state_<b>]`` energy。 ``with_vectors`` のとき
   ``eigenvectors__<b>`` complex128 ``[basis_<b>, state_<b>]`` dimensionless
   （固有ベクトルを列に。エネルギーは昇順）。 ``sz-free`` の基底はスピン軌道
   ``site + Nsite * spin``\ 、 ``spin-up`` と ``spin-down`` の基底はサイトです。
   フィールド ``nsite``\ 、 ``two_sz``\ 、 ``blocks``\ （元のブロック名）。

``uhfr_green``
   ``green`` complex128 ``[so_i, so_j]`` dimensionless（スピン軌道
   ``site + Nsite * spin`` についての :math:`\langle c^\dagger_i c_j\rangle`\ ）。
   ``pairs`` int64 ``[line, pair_field]`` index（ファイルの各行の列 ``i, s, j, t``\ 、
   ファイルの順）。 ``mask`` bool ``[so_i, so_j]`` dimensionless（ファイルに
   その要素があるところで真）。フィールド ``nsite``\ 、
   ``two_sz``\ 、 ``onebodyg``\ 、 ``index``\ 。

``uhfr_order``\ 、 ``uhfk_order``
   ORDER。

``bands``
   ``k_index`` int64 ``[k, basis]`` index（c）。 ``k_unit`` float64 ``[basis,
   xyz]`` inverse_length（逆格子の各基本ベクトルに沿ったメッシュのデカルト座標
   での刻み ``b_i / N_i`` を行に、2π 込み）。 ``k_cart`` float64 ``[k, xyz]``
   inverse_length（c、 ``k_index @ k_unit`` に等しい）。
   ``energies`` float64 ``[k, band]`` energy（整列していない。ハミルトニアンの
   ブロックを順に並べたもの）。 ``sort_index`` int64 ``[k, band]`` index
   （ ``np.argsort(energies, axis=1, kind="stable")``\ ）。 ``with_vectors`` の
   とき ``eigenvectors`` complex128 ``[k, basis_state, band]`` dimensionless
   （列 ``l`` が ``energies[k, l]`` に対応）。フィールド ``single_reservoir``\ 、
   ``mu``\ 、 ``mu_groups``\ 、 ``homo``\ 、 ``lumo``\ 、 ``gap``\ （energy）、
   ``spin_orbital``\ 、 ``index_convention``\ 。

``uhfk_green``
   ``green`` complex128 ``[r, spin_i, orb_i, spin_j, orb_j]`` dimensionless
   （ファイルになければ省かれ、理由は ``notes`` に）。 ``r_index`` int64 ``[r,
   basis]`` index（c。 ``(rx, ry, rz)`` でそれぞれ [0, N\ :sub:`i`)、
   ``r = rz + Nz (ry + Ny rx)``\ ）。副格子の計算では加えて ``sublattice__green`` ``[r_sub,
   spin_i, sorb_i, spin_j, sorb_j]`` と ``sublattice__r_index`` ``[r_sub,
   basis]``\ （c）。フィールド ``cell_shape``\ 、 ``sublattice_cell_shape``\ 、
   ``spin_orbital``\ 、 ``index_convention``\ 、 ``member``\ 。

``chi0q``\ 、 ``chiq``
   ``values`` complex128 inverse_energy_per_cell。次元は保存された配置に従い、
   スピンの軸は ``spin``\ 、 ``freq``\ 、 ``q``\ 、軌道の軸は順に ``o1`` …
   ``o4`` です。フィールド ``dims_note``\ （NetCDF では ``values`` の属性にも）が
   フィールド ``spin_layout`` に応じて軌道の添字を説明します: ``spin_block``
   （すべての ``chiq``\ 。スピンを持つバブル）は ``"spin-block index A = s * norb
   + a"``\ 、 ``spin_free`` は ``"orbitals, spin-independent"``\ 、 ``spin_diag``
   は ``"leading spin axis; orbitals per spin"``\ 。 ``reduced`` の方式は軌道の軸が
   二つ、 ``general`` の方式は四つで、軌道の組 ``(a, c), (b, d)`` の順に並び、
   密度の要素は ``o1 = o2``\ 、 ``o3 = o4`` です。符号は
   ``chi0 = -(T/N) Σ G G`` のもので、静的な振動数で正、どの感受率も同じです。
   FREQ（ボソン）と QGRID。フィールド ``kind``\ 、
   ``producer``\ 、 ``scheme``\ 、 ``spin_layout``\ 、 ``norb``\ 、 ``nd``\ 、
   ``chi_convention``\ 、 ``spin_orbital``\ 、 ``dims_note``\ 。同一サイトのペア空間で
   解いた general FLEX の計算のコンパクトなアーカイブ（\ :ref:`rpa_chiq_pair_space`\ ）は
   4本の軌道脚を持たないので、エクスポートが拒否します。\ ``strict=False``
   （デフォルト）ではそのエントリーは飛ばされ、UserWarning が1回出て
   ``metadata["skipped"]``\ に記録されます。\ ``strict=True``\ ではエクスポートが
   失敗します。FLEX を\ ``[file.output] chi_full = true``\ でやり直すか、
   ``include=``\ で\ ``chi0q``\ を除いてください（\ ``spin_charge``\ のエントリーは
   コンパクトな計算もエクスポートします）。

``spin_charge``
   ``chi_s``\ 、 ``chi_c`` complex128 ``[freq, q, orb_a, orb_b]``\ 。
   ``chi_s_total``\ 、 ``chi_c_total`` complex128 ``[freq, q]``\ （すべての軌道の
   組についての和）。inverse_energy_per_cell で、 ``read_spin_charge`` の規約
   （スピン上向きの行、因子 1/2 なし）に従います。FREQ と QGRID。フィールド
   ``su2_residual``\ （dimensionless）、 ``convention``\ 。

``flex_green``
   ``green`` complex128 ``[block, freq, q, o1, o2]`` inverse_energy。FREQ
   （フェルミオン）と QGRID。フィールド ``beta``\ （inverse_energy）、
   ``spin_orbital``\ 、 ``index_convention``\ 。

``flex_sigma``
   ``sigma`` と ``sigma_fluct`` complex128 ``[block, freq, q, o1, o2]`` energy。
   ``sigma_static`` energy、次元は保存された形に従い ``[block, freq_static, q,
   o1, o2]``\ （ ``freq_static`` は長さ 1）、 ``[block, freq, q, o1, o2]`` または
   ``[block, q, o1, o2]``\ 。 ``flex_hf_double_counting`` が ``"none"``
   以外の計算では、 ``sigma_static`` を作るときに Hartree-Fock 項から差し引いた
   行列 ``sigma_hf_dc`` complex128 energy も
   加わります（次元は ``sigma_static`` と同じ）。FREQ と QGRID。フィールド
   ``convention``\ 、 ``cell_shape``\ 、 ``spin_orbital``\ 、
   ``index_convention``\ 。 ``sigma_hf_dc`` があるときは
   ``hf_double_counting``\ （補正の方式）も加わります。

``bond_archive``
   ``delta_r`` int64 ``[channel, basis]`` lattice_vectors。フィールド
   ``schema``\ 、 ``spin_orbital``\ 、 ``layout``\ 、 ``block_layout``\ 、
   ``n_channels``\ 、 ``norb``\ 、 ``nd``\ 、 ``nmat``\ 、 ``cell_shape``\ 、
   ``beta``\ （inverse_energy）、 ``types``\ 、 ``scf_converged``\ 、
   ``scf_iterations``\ 、 ``member_shapes``\ 。アーカイブのヘッダだけを書き出し、
   感受率の配列は書き出しません。

``pairing_eigenvalues``
   固有値の表の列 ``c`` ごとに一つの配列 ``table__<c>`` ``[eig]``\ 。 ``index`` と
   ``match`` は int64 index、 ``re``\ 、 ``im``\ 、 ``abs`` と重み ``w_psi``\ 、
   ``w_dx``\ 、 ``w_dy``\ 、 ``w_dz``\ 、 ``w_even_w``\ 、 ``w_odd_w`` は float64
   dimensionless。どの列も省かれることがあります: ``solver_mode =
   "iteration"`` では表は空、スピン軌道と古い形式のファイルには ``match`` が
   なく、重みの列はファイルにあるときだけです。フィールド ``leading``\ 、
   ``leading_imag``\ 、 ``iteration_value``\ （dimensionless）、 ``converged``\ 、
   ``status``\ 、 ``iteration_converged``\ 、 ``frequency``\ 、 ``channel``\ 、
   ``spin_orbital``\ 、 ``header``\ 、 ``table_columns``\ 。

``pairing_gap``
   ``gap`` complex128 ``[orb_a, orb_b, kx, ky, kz]``\ （動的な計算では末尾に
   ``freq``\ ）、単位 arbitrary（固有ベクトル。スピン軌道の計算では ``orb_a`` と
   ``orb_b`` は ``2 norb`` 個のスピンブロックの添字 ``A = spin * norb + orb``\ ）。
   ``kx_fractional``\ 、
   ``ky_fractional``\ 、 ``kz_fractional`` float64 ``[kx]``\ 、 ``[ky]``\ 、
   ``[kz]`` reciprocal_fractional（c、範囲 [0, 1)）。動的な計算では FREQ
   （フェルミオン）。 ``with_vectors`` のとき ``eigenvectors`` complex128
   ``[eig, orb_a, orb_b, kx, ky, kz]`` arbitrary。フィールド ``pairing_type``\ 、
   ``channel_model``\ 、 ``frequency``\ 、 ``index_convention``\ 、
   ``spin_orbital``\ 、 ``converged``\ 、 ``spin_weights``\ 、 ``sz_report``\ 、
   ``sector_weights``\ 、 ``frequency_parity_weights``\ 、 ``pauli_leakage``\ 、
   ``eigenvalue``\ 、 ``parity_residual``\ （重みと残差は dimensionless）。
   スピン軌道の静的な計算では ``gap.npz`` だけを読みます（注記 "gap.dat is not
   read in spin-orbital runs"）。

``gap_symmetry``
   配列なし。フィールド ``point_group``\ 、 ``weights``\ （dimensionless）、
   ``dominant``\ 、 ``labels``\ 、 ``completeness_residual``\ （dimensionless）、
   ``tied_irreps``\ 、 ``parity_consistent``\ 、 ``frequency``\ 、 ``converged``\ 。

添字の規約: ``uhfk_green`` のフィールド ``index_convention`` は
``"spin axis, then orbital"``\ 、スピン軌道モードでは ``"interleaved
2*orb+spin (spin-orbital mode; spin axis of length 1)"`` です。 ``bands`` では
スピンの軸を持たない固有ベクトルの行を説明し、 ``"eigenvector rows:
spin-block index s * norb + orb; columns: the Hamiltonian blocks one after
another, unsorted"``\ 、スピン軌道モードでは ``"eigenvector rows:
interleaved 2*orb+spin (spin-orbital mode); columns: the Hamiltonian blocks
one after another, unsorted"`` です。

書き出さない出力
----------------

次の出力キーは、計算の入力が設定していれば、そのファイルがあるかどうかに
かかわらず ``not_exported``\ （ ``kind`` は ``"output_key"``\ ）に挙げられます
（ないファイルは何も読みません。変化の報告がそれを ``"missing"`` と記録するのは、
書き出すエントリがそのキーを読むときだけです）:

.. list-table::
   :header-rows: 1
   :widths: 12 35 53

   * - モード
     - 出力キー
     - 理由
   * - UHFr
     - ``initial``\ 、 ``fij``
     - no reader in this version（この版には読み込み関数がない）
   * - UHFk
     - ``initial``\ 、 ``rpa``\ 、 ``export_hamiltonian``
     - no reader in this version（この版には読み込み関数がない）
   * - UHFk
     - ``onebodyg``
     - not read by this version (issue #357)（この版では読まない）
   * - FLEX
     - ``chiq``\ （スピン軌道でなく、ファイルがない）
     - read_chiq が FLEX の chiq を読むのはスピン軌道モードだけ。スピンと電荷の
       チャネルは ``spin_charge`` として書き出される
   * - FLEX
     - ``chiq``\ （スピン軌道でなく、スピン分解した Transfer ファイル、ファイルがない）
     - FLEX はここでスピンを持つ chiq を書くが、read_chiq はそれをスピン軌道
       モードでだけ読む。 ``chiq_s`` と ``chiq_c`` は解決されない
       （ ``run.meta["unresolved_outputs"]``\ ）

存在する FLEX の ``chiq`` ファイルは ``scf_status`` が（その収束の記録を）読むので、
ここには挙げません。ただし、計算が ``flex_hartree_fock`` も
``longitudinal_bond_channels`` もなしに SCF を 0 回行ったとき（状態ファイルの
反復回数が 0、状態ファイルがなければ ``IterationMax`` が 0）は、
``read_scf_status`` はどのアーカイブも読まないので、以前の計算から残ったその
ファイルは上の理由で挙げられます。

入力ファイルなしで開いた計算では、入力ファイルがあるときだけエントリが読む出力
（ ``print_check`` など）の理由は "needs the input file" です。

単位
----

すべての配列とフィールドの単位は次のキーのどれかです（ ``conventions.units``
にもあります）:

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - キー
     - 意味
   * - ``energy``
     - Transfer（ホッピング）ファイルのエネルギーの単位
   * - ``inverse_energy``
     - その逆数（G(iω)、β）
   * - ``inverse_energy_per_cell``
     - （超）格子あたりのエネルギーの逆数: 超格子の軌道を数えるので、和は
       SubShape の体積に比例する（χ、χ0）
   * - ``hbar``
     - ħ を単位とするスピン。 ``energy.dat`` の ``Sz`` の規約
   * - ``electrons``
     - 電子の数
   * - ``dimensionless``
     - 無次元の数（⟨c†c⟩、エルミート行列の固有ベクトル、重み、λ、残差、フラグ）
   * - ``arbitrary``
     - 固有ベクトルの規格化（ ``hwave_sc`` のギャップ）
   * - ``index``
     - 整数の添字またはラベル
   * - ``reciprocal_fractional``
     - 逆格子の基底での座標、2π を含まない（範囲は配列ごとに記載）
   * - ``inverse_length``
     - デカルト座標の波数ベクトル、2π を含む、Geometry の長さの単位の逆数
   * - ``lattice_fractional``
     - 格子ベクトルを単位とする座標
   * - ``lattice_vectors``
     - 格子ベクトルの整数倍

名前
----

- 配列は ``<entry>__<field>[__<component>]``\ 、次元は ``<entry>__dim_<d>`` です。
  各部分は ``[a-z0-9]+(_[a-z0-9]+)*`` に合うので、 ``__`` は区切りとしてだけ
  現れます。フィールドは二つの固定した部分を持つこともあります
  （ ``sublattice__green``\ 、 ``table__re``\ ）。
- 配列名が部分 ``real``\ 、 ``imag``\ 、 ``missing`` で終わることはなく、
  エントリやフィールドの部分が ``dim_`` で始まることもありません。予約された
  形になる動的な成分（下記）には番号が付きます: ``dim_x`` は ``dim_x_2`` になり、
  次元名とは衝突しません（成分を持つ配列名は三つ以上の部分、次元名は二つの部分
  からなる）。
- 次元はエントリの間で共有されません。 ``chi0q__dim_q`` と ``chiq__dim_q`` は、
  長さが同じでも別の次元です。エントリの中では、次元の長さは一つです。
- 動的な成分（UHFr のブロック名）はエスケープされます: 小文字にし、
  ``[a-z0-9]`` 以外の文字を ``_`` に、続く ``_`` を一つにし、先頭と末尾の ``_`` を
  除きます。空になれば ``x``\ 、予約された結果や使用済みの名前には ``_2``\ 、
  ``_3``\ 、... を付けます（元の名前は整列した順に処理します）。
  ``arrays[name].component`` はエスケープ後の文字列、 ``component_original`` は
  両者が異なるときの元の文字列です（ ``sz-free`` → ``sz_free``\ ）。
- 複素数の配列: ``arrays.npz`` では複素数のままです。NetCDF では配列
  ``<name>`` は二つの変数 ``<name>__real`` と ``<name>__imag``\ （実部の dtype）に
  なります。最後の部分 ``real`` と ``imag`` が予約されているのはこのためです。

NetCDF の構成
-------------

``arrays.nc`` はすべてをルートグループに持つ一つの NetCDF-4/HDF5 ファイルで、
（xarray を通さず）h5netcdf で書かれます:

- 大域属性: ``format``\ 、 ``format_version``\ 、 ``content``\ 、
  ``metadata_file = "metadata.json"``\ 、 ``complex_rule``\ 、 ``bool_rule``\ 、
  必要なら ``coordinates``\ （下記）。属性は文字列か整数で、空（None）の属性は
  ありません。
- 次元 ``<entry>__dim_<d>`` とその長さ。h5netcdf は長さ 0 の次元を\ *無制限*\ の
  次元として作りますが、xarray は長さ 0 の普通の次元として読みます。
- 変数: bool、整数、実数の配列は配列名で。複素数の配列は ``<name>__real`` と
  ``<name>__imag`` で、属性 ``complex_name = "<name>"`` と ``part = "real"``
  または ``"imag"`` を持ちます。bool の配列は属性 ``dtype = "bool"`` を付けた int8
  です（xarray は bool に戻し、他の読み手には 0 と 1 に見えます）。
- 各変数の属性: ``units``\ 、 ``entry``\ 、 ``field``\ 、 ``description``\ 。
  ``chi0q`` と ``chiq`` の ``values`` には ``dims_note``\ （その軸には付けない）、
  名前をエスケープしたときは ``component_original``\ 。
- 座標: どの座標変数も ``hwave_role = "coordinate"`` を持ちます。データ変数は
  ``coordinates`` 属性に、同じエントリの座標変数のうち、その次元がすべてデータ
  変数の次元であるもの（CF の補助座標の規則）を挙げるので、xarray はそれらを
  インデックスでない座標にします（ ``arrays[name].netcdf_coordinate =
  "variable"``\ 。例: 感受率の FREQ の軸）。どのデータ変数にも挙げられない
  座標変数（ ``q_index`` ``[q, basis]``\ 、 ``r_index`` ``[r, basis]``\ 、座標だけの
  エントリの軸など）はファイル全体の ``coordinates`` 属性に書かれ、xarray は
  これもデータセットの座標にし、 ``ds.attrs`` には表示しません
  （ ``netcdf_coordinate = "file"``\ ）。
- 配列のない書き出しは、大域属性だけを持つ正しいファイルになります。

JSON の値と上限
---------------

埋め込んだ ``inventory``\ （それ自身の書式の規則に従う）の外では、値は一つの
規則で書かれます:

- ``null``\ 、真偽値、整数、文字列はそのまま。numpy のスカラーは Python の値に。
- 有限の浮動小数点数は数として。有限でない数は ``{"nonfinite": "nan"}``\ 、
  ``{"nonfinite": "inf"}`` または ``{"nonfinite": "-inf"}``\ 。複素数は同じ規則で
  ``{"real": ..., "imag": ...}``\ 。
- 分数は ``"p/q"``\ 、バイト列は ``{"bytes_hex": "..."}``\ 、パスはそのパス
  対応表のキー（ `パス`_ ）。
- マッピングと名前付きのフィールドを持つ記録はオブジェクトとして、\ **キーで
  整列**\ （例外: energy の ``values`` はファイルの順の ``[key, value]`` の組）。リストとタプルはその順のリスト。集合は
  各要素のコンパクトな JSON の文字列で整列したリスト。
- 小さな数値の配列（4096 要素以下）は入れ子のリスト。それより大きいものや
  数値でないものは ``{"omitted_array": {"shape": [...], "dtype": "..."}}``
  （エントリの配列はここではなく ``arrays.npz`` にあります）。これは切り詰め
  ではなく、 ``truncation_notes`` には挙げません。

上限はエントリの ``fields``\ 、 ``meta``\ 、 ``notes``\ 、 ``legacy_notes``\ 、
``provenance``\ 、 ``reader_args`` と、 ``skipped``\ 、 ``inputs``\ 、 ``options``
に適用されます:

- UTF-8 で 16 384 バイトを超える文字列は文字の境界で切られ、
  ``"…[truncated <n> bytes]"`` で終わります。
- 10 000 項目を超えるリストは ``{"truncated": {"kind": "list", "length":
  n}}``\ 、1 000 キーを超えるマッピングは ``{"truncated": {"kind": "mapping",
  "keys": n}}``\ 、32 段より深い入れ子は ``{"truncated": {"kind": "depth",
  "depth": 32}}`` になります。
- ``metadata.json`` 全体が 64 MiB を超えるときは、エントリの ``meta``\ 、次に
  ``fields`` のブロックを（コンパクトな JSON の大きさで）大きい順に
  ``{"truncated": {"kind": "size", "bytes": n}}`` で置き換え、収まるまで続けます。
  置き換えは、書かれるファイル（ ``truncation_notes`` の記録を含む）が小さく
  なるときだけ行います。それでも収まらなければ書き出しは ``ValueError`` で
  失敗し、何も残しません。

切り詰めるたびに ``truncation_notes`` に記録を一つ加えます:
``{"json_path": <RFC 6901 の JSON ポインタ、例 "/entries/bands/meta/notes/3">,
"kind": "string" | "list" | "mapping" | "depth" | "size", "entry": <エントリ名、
エントリの外なら null>}``\ 。上限のためにエントリが飛ばされることはありません。

自由な文章（ ``notes``\ 、 ``skipped[].message``\ ）からは、計算のルート
ディレクトリの絶対パスが除かれます（ ``<root>/`` は空に、 ``<root>`` だけなら
``.`` に）。ルートの外のファイルは絶対パスのまま現れることがあります。

パス
----

``inventory`` の外に書く元ファイルのパス（ ``sources``\ 、入力の記録、
``options.base_dir``\ 、 ``reader_args.base_dir``\ 、 ``source.input_path``\ 、
来歴の元ファイル、下に挙げる
読み込み関数の ``meta`` のパスを持つフィールド）はすべて
**パス対応表のキー**\ です。一覧と同じ形で、計算のルートディレクトリの中なら
そこからの相対 POSIX パス、外なら絶対 POSIX パスです。 ``paths`` はこれらの
キーを書き出しに対応づけます:

- ``source_root``: 書き出しのディレクトリから見た計算のルート（POSIX）、
  求められないとき（別のドライブ）は ``null``\ 。
- ``source_root_absolute``: ルートの絶対 POSIX パス（一覧の ``path_base`` と
  同じ）。
- ``files``: ``{key: {"export_relative": <書き出しのディレクトリからの相対 POSIX
  パス、別のドライブなら null>, "outside_root": bool}}``\ 、キーの順。

``..`` は物理的にたどられるので、相対の形は書き出しの実ディレクトリ（シンボリック
リンクを解決した親）から求めます。元ファイルのパスは一覧と同じく字句どおりに
取ります（macOS では ``/tmp`` は ``/private/tmp`` へのシンボリックリンクなので、
``/tmp`` の下に書いた書き出しの相対の形は ``/private/tmp`` から求まります）。
書き出しの中のファイル（ ``arrays.npz``\ 、 ``arrays.nc``\ 、
``input/...``\ ）は書き出しのディレクトリからの相対 POSIX パスで、 ``files`` と
``inputs[].copied_as`` にだけ現れます。

読み込み関数の ``meta`` のうちパスを持つフィールド（ ``*`` はリストの各要素、
``{}`` はマッピングの各キー）もパス対応表のキーで書きます:

- ``scf_status``: ``meta.sources.*``\ 、 ``meta.residual_from``\ 、
  ``meta.payload_kind``\ 、 ``meta.map_iteration``\ 、
  ``meta.hf_density_error`` のキー（値ではない。FLEX の計算）。
- ``chi0q``\ 、 ``chiq``: ``meta.block_layout.file``\ 。
- ``spin_charge``: ``meta.extra_members[].source``\ 。
- ``flex_sigma``: ``meta.green``\ 。
- ``bond_archive``: ``meta.green_file``\ 。
- ``uhfr_order``\ 、 ``uhfk_order``: ``meta.order_floor_residual_file``\ 。
- ``uhfk_order``: ``meta.geometry``\ 。

読み込み関数のほかの文章（ ``notes``\ 、 ``legacy_notes``\ 、 ``meta`` の自由な
文章の値）は書き換えません。

入力の記録
----------

入力ファイルがあるとき、 ``inputs`` は TOML ファイル（役割 ``toml``\ ）を最初に、
続いて ``[file.input.interaction]`` の相互作用ファイル（役割はキーの小文字）と
``[file.input]`` の開始ファイルをまとめて、役割（大文字小文字を区別せず）、
キーの順に並べます。各記録のキーは ``role``\ 、 ``key``\ （TOML に書かれたとおり）、
``value``\ 、 ``source``\ （字句どおりのパスのパス対応表のキー）、 ``resolved``
（実パスのパス対応表のキー、同じなら ``null``\ ）、 ``symlink``\ 、 ``exists``\ 、
``size``\ 、 ``sha256``\ 、 ``copied_as``\ （ ``"input/..."`` または ``null``\ ）、
``status``\ 、 ``note`` です。

``status`` は次のどれかです:

- ``"copied"``\ （ ``copy_inputs=True``\ ）または ``"hashed"``
  （ ``copy_inputs=False``\ ）: 実パスから一度だけ読んだバイト列（コピーした
  ときは書いたバイト列）の大きさと SHA-256。
- ``"missing"``: ファイルがないか、リンク切れのシンボリックリンク（ ``exists`` は
  偽）。「存在しない」だけが該当し、ファイルを調べるときのそれ以外のエラー
  （権限がない、シンボリックリンクの循環、入出力のエラー）では書き出しが
  失敗します。
- ``"invalid"``: キーを解決できない（値が文字列でないなど）か、普通のファイル
  以外（ディレクトリなど）を指す。理由は ``note`` に。
- ``"not_copied"``: ``[file.input]`` の開始ファイル。 ``key`` と ``value`` と
  ``note = "a [file.input] file; not resolved or copied"`` を記録し、
  ``source``\ 、 ``resolved``\ 、 ``symlink``\ 、 ``exists``\ 、 ``size``\ 、
  ``sha256``\ 、 ``copied_as`` は ``null`` です。

ソルバーが大文字小文字を区別せずに読む開始ファイルのキー（ ``trans_mod``\ 、
``green_init``\ 、 ``chi0q_init``\ ）が二通りに書かれている（例: ``trans_mod`` と
``Trans_Mod``\ ）と、 ``key`` と ``value`` が ``null`` でソルバーのメッセージを
``note`` に持つ ``"invalid"`` の記録が一つできます。UHFr は ``initial`` や
``onebodyg`` の二通りの書き方のうち最後のものを読みます。それを
``"not_copied"``\ 、前のものを読まれる方を挙げた注記付きの ``"invalid"`` として
記録します。

開始ファイルはソルバーが読むとおりに探します: UHFr の ``initial`` と
``onebodyg`` は大文字小文字を区別せず、UHFk、RPA、FLEX は ``[file.input]`` の
キーを大文字小文字どおりに、RPA と FLEX はさらに ``trans_mod``\ 、
``green_init``\ 、 ``chi0q_init`` を大文字小文字を区別せずに探します。これらの
モードでない ``hwave_sc`` の計算では ``trans_mod`` と ``green_init``\ 、
``chi0q_mode = "calc"`` なら ``chi0q_init`` も探します。

コピーの名前は ``input/<役割>__<ファイル名>`` で、TOML ファイルには ``.copy`` が
付きます。 ``[A-Za-z0-9._-]`` 以外の文字は ``_`` になり、先頭のドットと末尾の
ドットや空白は除かれます。役割は 40 文字、ファイル名は 100 文字（16 文字以下の
拡張子は残す）、名前全体は 160 文字で切られ、名前は大文字小文字を区別せずに一意に
されます（拡張子の前に ``__2``\ 、 ``__3``\ 、...）。同じファイル（デバイスと
inode 番号が同じもの、inode 番号のないファイルシステムでは実パスが同じもの）を
指す二つのキーはコピーを一つ共有します。 ``input/`` は最初のコピーのときに
作られます。TOML の記録は解決した入力ファイルを指します
（ ``open_run`` が解決するため）。シンボリックリンクを通した TOML はリンク先で
記録されます。

入力ファイルなしで開いた計算では ``inputs = []`` で、 ``not_exported`` に
``kind`` が ``"input"`` の記録が入ります。

元ファイルの変化
----------------

元ファイルは、書き出しが最初に出会ったとき（書き出すエントリの出力と入力ファイル
は開始時、読み込み関数の他のファイルと入力ファイルは読んだとき。書き出さない
エントリの出力は見ません）と、 ``metadata.json`` を書く前に
もう一度 stat されます。 ``changed_during_export`` は ``path``\ （パス対応表の
キー）の順に ``{"path", "change", "detail"}`` を挙げます。 ``change`` は
``"modified"``\ （大きさまたは更新時刻）、 ``"replaced"``\ （別のファイル）、
``"deleted"``\ 、 ``"missing"``\ （最初に出会ったときになかった。
``detail = "missing when first met"``\ 。例: 入力で設定されているが計算が
書かなかった出力）、 ``"unstatable"``\ （ ``detail`` はエラー名）です。記録が
あれば ``UserWarning`` も一つ出ます。これは最善努力の変化の報告で、一貫性の検査
ではありません。ファイルは最初に出会ったときの状態と比べられ、何もロックしません。

決定性
------

``deterministic=True`` のとき:

- ``created`` と ``environment`` は ``null``\ 。キーの順は固定され、マッピングと
  集合は整列され、 ``arrays.npz`` のメンバーの時刻は固定です。
- 同じ絶対位置にある変わらない計算を、同じ版の H-wave と同じオプションで、相対
  位置の同じ書き出し先（例: ``/tmp/run`` の計算に対して ``/tmp/a/out`` と
  ``/tmp/b/out``\ ）に書き出すと、 ``metadata.json`` と ``arrays.npz`` はバイト
  単位で一致します。一致するのはこのときだけです。 ``paths`` は元の位置
  （ ``source_root``\ 、 ``source_root_absolute``\ 、 ``export_relative``\ ）を
  記録するので、元や書き出し先の位置が違えばバイト列も違います。
- 上の型付きのパスのフィールドと、読み込み関数の ``meta`` のパスを持つ
  フィールドでは、計算のルートの中のパスはすべて相対で、ホストに依存しません。

対象外: ``arrays.nc``\ （HDF5 のファイルはバイト単位で安定しません）と、元を
指す絶対パスの文字列（ ``inventory.path_base``\ 、
``paths.source_root_absolute``\ 、ルートの外のパス）。

エラーと警告
------------

- **引数のエラー**\ （ ``ValueError``\ 、 ``TypeError``\ 、 ``FileExistsError``\ 、
  ``FileNotFoundError``\ 、 ``ImportError``\ ）は計算を開く前に送出されます。
  計算を開くと ``open_run`` と ``discover_run`` のエラーが送出されることが
  あります。
- **読み込み関数の拒否**\ だけが、書き出しで飛ばせるエラーです: エントリの公開の
  読み込み関数の呼び出しの中で送出された ``ResultsError``\ 、 ``ValueError``
  または ``OSError``\ 。 ``strict=False`` ではエントリを ``skipped`` に記録し、
  飛ばしたエントリを挙げる ``UserWarning`` を一つ出します。 ``strict=True`` では
  読み込み関数の例外を送出します。
- **それ以外はすべて伝わります**\ （ ``strict`` によらず）: 読み込み関数の結果を
  処理する書き出し自身のエラー、書き込み、コピー、ハッシュのエラー、NetCDF の
  エラー、 ``KeyboardInterrupt``\ 。何も残りません。そのあと ``dest`` は存在
  しません。
- **警告**\ （ ``UserWarning``\ 、それぞれ一つ）: 飛ばしたエントリ、予定したどの
  エントリも使わない秩序のオプション、変わったかなかった元ファイル。どれも
  ``dest`` が完成してから出ます。 ``-W error`` のもとでは、書き出しができて
  いるのに呼び出しが例外を送出します。飛ばしたエントリは警告だけなので、
  すべてのエントリが必要なら ``strict=True`` を渡すか ``metadata["skipped"]``
  を確かめてください。

書き出し先と一時ディレクトリ
----------------------------

``dest`` は新しくなければなりません。書き出しは兄弟の一時ディレクトリ
``.hwave-export-<16 桁の 16 進数>``\ （プロセスの umask で作成）に書かれ、
``metadata.json`` を書いたあと ``dest`` に名前を変えます。エラーのときは一時
ディレクトリを削除します。書き出しの間に他から ``dest`` が作られると、名前の変更が
失敗し ``FileExistsError`` になります。POSIX では、同時に作られた\ *空の*\ ディレクトリは
名前の変更で置き換えられ、これは許容しています。

書き出しは\ **クラッシュに対して耐久的ではありません**\ 。何も fsync しません。
停電やプロセスの強制終了のあと、 ``.hwave-export-*`` ディレクトリが残ったり、
名前を変えた ``dest`` が不完全なファイルを持ったりすることがあります。
``metadata.json`` が解析できるときだけ書き出しを完全とみなしてください。残った
``.hwave-export-*`` ディレクトリはどの書き出しのものでもなく、そのディレクトリで
書き出しが動いていなければ削除して構いません。

プラットフォーム
----------------

Linux と macOS に対応し、テストしています。Windows は最善努力で、テストして
いません。コピーにはそこで有効な名前が付き、別のドライブのパスには相対の形が
なく（ ``paths`` では ``null``\ ）、最後の名前の変更は既存の ``dest`` を拒否します。

追加パッケージの版
------------------

extra ``export``\ （ ``pip install "hwave[export]"``\ ）が求めるもの:

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - パッケージ
     - 版
     - この範囲の理由
   * - h5netcdf
     - ≥ 1.8.0、< 2
     - ``arrays.nc`` を書く。xarray ≥ 2026.9 は h5netcdf < 1.8.0 のファイルを
       開けない
   * - h5py
     - ≥ 3.11、< 4
     - h5netcdf の HDF5 の層。3.11 が numpy 2 向けの最初のビルド
   * - xarray
     - ≥ 2024.6、< 2026.12
     - ``arrays.nc`` を読む。2024.6 が numpy 2 に対応した最初の版
   * - pandas
     - ≥ 2.2.2、< 3.1.2
     - xarray が必要とする。それより古い wheel は numpy 2 で壊れる

上限は、pip と同じく、その版のプレリリースも除きます（h5netcdf 2.0.0rc1 は
``< 2`` を満たしません）。xarray と pandas の上限は、この版を用意したときに公開
から 2 週間たっていなかった版（xarray 2026.12.0、2026-12-03 公開。pandas 3.1.2、
2026-11-30 公開）を除くためだけのものです。xarray は 2026-12-17 以降、pandas は
2026-12-14 以降に見直し、それらの版を確かめたあと H-wave の後の版で上げます。
それまでは、事前の検査はそのような版を対応範囲より新しいと、対応する範囲を
添えて報告します。Python 3.10 では、pip はその Python に対応した最後の版
xarray 2025.6.1 を入れます。
