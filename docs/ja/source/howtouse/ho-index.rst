***********************************
基本的な使用方法
***********************************

- 必要なライブラリ・環境

    H-waveを利用するには、以下のプログラムとライブラリが必要です。

    - python 3.10 以降
    - numpy モジュール（1.26 以上 3 未満。CI では numpy 1.26 と 2.x を検証）
    - scipy モジュール
    - requests モジュール
    - tomli モジュール
    - threadpoolctl モジュール（3.1 以降。RPA と FLEX の小さな行列のバッチ求解で
      BLAS を 1 スレッドに抑え、そのスレッド並列版を有効にします。無い場合は
      警告を出して直列で実行します。H-wave と一緒にインストールされるため、
      以前の\ ``pip install "hwave[threads]"``\ は不要になりました（指定しても
      エラーにはなりません）。）
    - cupy モジュール（任意。``gpu = true``\ によるGPU実行にのみ必要です
      — RPA/FLEX は\ ``[mode.param]``\ 、動的 Eliashberg ソルバーは
      ``[eliashberg]``\ で指定。CUDAバージョンに合ったビルド済みwheel
      （CUDA 12.x なら\ ``pip install cupy-cuda12x``\ ）の利用を推奨します。詳細は
      `CuPyインストールガイド <https://docs.cupy.dev/en/stable/install.html>`_
      を参照してください。CuPyが無い場合、``gpu = true``\ は警告を出して
      CPU実行にフォールバックします。）
    - sparse-ir モジュール（任意。動的 Eliashberg ソルバーの IR 基底松原軸
      ``[eliashberg] matsubara_basis = "ir"``\ および FLEX ソルバーの
      ``[mode.param] matsubara_basis = "ir"``\ にのみ必要です。
      sparse-ir 2.1.5 以降と、その計算部分の pylibsparseir 0.10 以降が必要です。\ ``pip install "hwave[ir]"``\ （または\
      ``pip install "sparse-ir>=2.1.5" "pylibsparseir>=0.10"``\ ）でインストールできます。未導入で\ ``"ir"``
      を指定した場合はインストール手順つきの明示エラーになります。）
    - h5netcdf、h5py、xarray、pandas モジュール（任意。 ``hwave.results`` の
      ``export`` と ``export_scan`` の NetCDF 出力 ``fmt="netcdf"`` にのみ
      必要です。 ``pip install "hwave[export]"`` でインストールできます。
      :doc:`results_export` を参照してください。）
    - matplotlib モジュール（任意。 ``hwave.results`` の描画関数にのみ
      必要です。 ``pip install "hwave[plot]"`` でインストールできます。
      :doc:`results_plots` を参照してください。）

    なお、H-waveのUHFk、RPA、FLEXモードでは\ `numpy.fft <https://numpy.org/doc/stable/reference/generated/numpy.fft.fft.html>`_\ をFFT計算に利用しています。
    RPA・FLEX・動的Eliashbergソルバーの空間FFTは、オプトインの\ ``fft_workers``
    パラメータで並列FFTワーカーを指定した場合は\ `scipy.fft <https://docs.scipy.org/doc/scipy/reference/fft.html>`_\ に、
    GPU実行時は cuFFT に切り替わります。

- Python からの計算結果の読み込み

    ``hwave.results``\ パッケージを使うと、H-wave の計算の出力ファイルを Python から
    読み込めます。計算は、その入力 TOML ファイル、その計算のディレクトリ、または
    出力ファイル一つだけからでも開けます。例:

    .. code-block:: python

       import hwave.results as hr

       run = hr.open_run("input.toml")
       status = hr.read_scf_status(run)   # 収束判定・残差・反復回数
       energy = hr.read_energy(run)

    各読み込み関数は出力ファイルに記録された規約の情報と計算設定を確認し、出力が存在しない、
    この計算で書かれたものではない、または未知の形式である場合には、推測せずに
    ヒントつきのエラーを送出します。関数と結果の型の説明は docstring
    （例: ``help(hr)``\ ）を参照してください。

    どの関数から始めるか:

    .. list-table::
       :header-rows: 1
       :widths: 30 70

       * - 関数
         - 開くもの
       * - ``open_run(path)``
         - 入力 TOML ファイル。ソルバーが設定したとおりの計算を開きます。
           すべての読み込み関数が受け付けます。
       * - ``discover_run(directory)``
         - 計算のディレクトリ。入力ファイルが一つならその計算、複数なら
           ``input_file=``\ で一つを指定しない限りエラー、一つもなければ、
           そこにある出力ファイルを内容で見つけたもの（入力ファイルなしで
           開いた計算）です。
       * - ``find_runs(root)``
         - 計算のツリー。\ ``root``\ 以下の入力ファイルを整列して返します。
       * - ``open_output(path)``
         - 出力ファイル一つ。その計算の入力ファイルなしで開きます。
       * - ``inventory(target)``
         - 計算（またはファイル一つ）が書いたものの一覧。配列は読み込みません。
       * - ``detect_kind(path)``
         - ファイル一つが何を保持しているか。内容から判定します。

    次の二つの規則がつねに成り立ちます。ファイルは内容で識別され、名前で
    識別されることはありません。入力ファイルなしで開いた計算を読めるのは
    ``read_energy``\ 、\ ``read_scf_status``\ 、\ ``inventory``\ だけです。
    他の読み込み関数は入力の格子・軌道・パラメータを必要とし、そのような計算を
    ヒントつきで拒否します。計算の検出と出力の一覧については、この項目の最後で
    説明します。

    同じパッケージで RPA・FLEX の計算と\ ``hwave_sc``\ の出力も読み込めます。

    - RPA・FLEX の感受率: ``read_chi0q``\ と\ ``read_chiq``\ は保存された配列を、
      ``density_block``\ はその 2 つのスピンの密度-密度ブロックを、
      ``read_spin_charge``\ は一つの決まった規約（後述）でのスピン感受率と電荷感受率を
      返します。\ ``chi_peak``\ 、\ ``q_path``\ 、\ ``on_grid``\ は、それぞれ
      q についての静的なピーク、q 点の経路に沿った静的な値、q メッシュ上の値を与えます。
    - FLEX: ``read_flex_green``\ と\ ``read_flex_sigma``\ はグリーン関数と
      自己エネルギーを読み込み、\ ``read_bond_archive_summary``\ は
      ``longitudinal_bond``\ アーカイブの内容をヘッダから要約します。
      ``read_scf_status``\ と\ ``read_energy``\ も FLEX の計算に使えます。IR ノード上の
      まま書き出した FLEX のファイル（\ ``write_densified = false``\ ）は、密評価した出力を
      書き出すよう促すメッセージとともに拒否されます。IR 基底上の Hartree-Fock 計算が
      密評価して書き出した分割形式の\ ``sigma.npz``\ は、一様グリッドのものと同様に読みます。
    - ``hwave_sc``\ : ``read_pairing_eigenvalues``\ は固有値ファイルを、
      ``read_pairing_gap``\ はギャップ（\ ``gap.dat``\ 、オンサイトの相互作用の
      スピン軌道の計算では\ ``gap.npz``\ 、動的な計算では\ ``gap_dynamic.npz``\ ）を
      読み込みます。静的なオフサイト（ボンド）のスピン軌道のギャップは読み込みません。
      計算は\ ``hwave_sc``\ に与えた入力ファイルで開いてください。

    例えば、超伝導のチュートリアル（\ ``docs/tutorial/Hubbard/SC``\ ）のディレクトリで
    ``hwave input.toml``\ と\ ``hwave_sc input.toml``\ を実行した後に:

    .. code-block:: python

       import hwave.results as hr

       run = hr.open_run("input.toml")
       sc = hr.read_spin_charge(run)        # chi_s, chi_c（規約は後述）
       peak = hr.chi_peak(sc, channel="s")  # q についての静的な chi_s_total の最大値
       print(peak.q_fractional, peak.value, peak.ties)
       path = hr.q_path(sc, [(0, 0, 0), (0.5, 0, 0), (0.5, 0.5, 0), (0, 0, 0)])
       grid = hr.on_grid(sc)                # 形状 (nfreq, Lx, Ly, Lz)
       # q_path と on_grid は channel="c" を指定しない限り channel="s" を読みます

       eig = hr.read_pairing_eigenvalues(run)
       print(eig.leading, eig.status)
       gap = hr.read_pairing_gap(run)
       print(gap.gap.shape, gap.parity_residual)

    これらの読み込み関数を使うときに知っておくべき点は次のとおりです。

    - **スピン・電荷の規約。** :math:`\chi^{\sigma\sigma'}_{ab}`\ をスピン
      :math:`\sigma, \sigma'`\ 、軌道\ :math:`a, b`\ の密度-密度ブロックとして、
      ``read_spin_charge``\ はスピン上向きの行を読みます:
      :math:`\chi_{s,ab} = \chi^{\uparrow\uparrow}_{ab} - \chi^{\uparrow\downarrow}_{ab}`\ 、
      :math:`\chi_{c,ab} = \chi^{\uparrow\uparrow}_{ab} + \chi^{\uparrow\downarrow}_{ab}`\
      （因子 1/2 なし）。SU(2) 対称な極限では\ :math:`\chi_s = 2\chi_{zz}`\ 、
      :math:`\chi_c = \chi_{nn}/2`\ です。因子 1/2 を付けないのは RPA と FLEX の値を
      そのまま比較できるようにするためで、Hubbard 相互作用ではこれらの値は FLEX が
      スピン・電荷チャネルとして保存する\ :math:`\chi_0/(1 \mp U\chi_0)`\ に等しくなります。
      ``chi_s_total``\ と\ ``chi_c_total``\ は全ての軌道の組\ :math:`(a, b)`\ に
      ついての和であり、トレースではありません。裸のバブル
      :math:`\chi_0 = -(T/N)\sum GG`\ は静的な振動数で正であり、全ての感受率は
      この定義の符号の規約のまま返されます（読み込み関数が符号を反転することは
      ありません。不安定性を越えると静的な値が負になることがあり、\ ``chi_peak``\ は
      そのことを注記します）。単位は Transfer のエネルギーの逆数で、(超)格子の単位胞あたりの
      値です。\ ``SubShape``\ を指定すると超格子の単位胞の軌道を数え、q は超格子の
      ブリルアンゾーンを走り、和は超格子の体積に比例します。
      ``su2_residual``\ は\ :math:`\chi^{\downarrow\downarrow}`\ と
      :math:`\chi^{\uparrow\uparrow}`\ 、\ :math:`\chi^{\downarrow\uparrow}`\ と
      :math:`\chi^{\uparrow\downarrow}`\ を比べます。これはこの上下スピンの対称性
      だけを調べるもので、完全な SU(2) 対称性は調べません（\ :math:`\chi_{xx} = \chi_{zz}`\
      は調べず、xy 面内の磁場では 0 になりえます）。スピンの分解を持たない FLEX の
      チャネルファイルでは\ ``None``\ です。上下スピンの対称性が破れている場合
      （Zeeman 磁場など）もスピン上向きの行の値を返し、警告を出して
      ``meta["su2_note"]``\ を設定します。4 つのスピンブロックは\ ``density_block``\
      で得られます。
    - **松原振動数。** ファイルのメンバー\ ``freq_index``\ （結果では
      ``freq.index``\ ）は ``Nmat`` 点の全グリッド上の添字
      :math:`n`\ を保存しています: ボソンは\ :math:`\nu_n = (2n - N_\mathrm{mat})\pi T`\ 、
      フェルミオンは\ :math:`\omega_n = (2n + 1 - N_\mathrm{mat})\pi T`\ です。
      静的な成分は\ ``freq.index == Nmat // 2``\ の位置にあります。その位置は
      ``matsubara_frequency``\ によって変わります。RPA はデフォルトではこの成分だけを、
      ``"all"``\ では全グリッドを出力します。配列の添字には
      ``freq.static_position``\ を使ってください。ファイルが静的な成分を持たない
      場合（およびフェルミオンの軸では常に）\ ``None``\ です。\ ``chi_peak``\ と
      ``q_path``\ には静的な成分が必要です。
    - **q と k の添字。** ``q.fractional``\ は\ :math:`[-1/2, 1/2)`\ にあります。
      ``on_grid``\ はシフトしない FFT の順序でメッシュ上に値を並べます: q = 0 は
      ``[:, 0, 0, 0]``\ 、\ :math:`(-1/2, -1/2, 0)`\ は\ ``[:, Lx//2, Ly//2, 0]``\
      です（\ ``Lx``\ と\ ``Ly``\ が偶数の場合。奇数の長さでは\ :math:`-1/2`\ に点はありません）。ギャップの\ ``k_fractional``\ は\ ``hwave_sc``\ の k メッシュで、
      :math:`[0, 1)`\ にあります。\ ``ChiPeak.ties > 1``\ は、複数の q 点が最大値と
      :math:`10^{-12}`\ の相対差以内で一致することを意味します（対称性で結ばれた点など）。
      保存された q の順で最初のものが返されます。
    - **固有値。** 報告される固有値は、指定したチャネルの固有値の実部の最大値であり、
      ``hwave_sc``\ が収束しなかった場合（終了ステータス 3）は NaN です。そのとき
      ``status``\ は\ ``"not_converged"``\ です。例外として、\ ``seed_eigenvector``\ と
      shift-invert の方法を使った動的な計算はシードで追跡したブランチを報告し、
      どちらの読み込み関数（\ ``read_pairing_eigenvalues``\ と\ ``read_pairing_gap``\ ）も
      ``meta["seed_tracked_branch"] = True``\ とします
      （\ :ref:`sc_seed_eigenvector`\ ）。表の最大値ではありません（表の行には
      逆のパリティのものも含まれます）。\ ``parity_residual``\ はギャップの k に
      ついてのパリティを調べるだけで、点群（s/d）への分解は行いません。
    - **FLEX の収束。** FLEX は収束状態のファイル\ ``scf_status.dat``\ を
      （収束しなかった場合にも）出力し、\ ``read_scf_status``\ はそれを読み込みます
      （:ref:`subsec:scf_status_flex.dat`\ を参照）。それ以前に出力されたものと
      ``scf_status = ""``\ の計算は従来どおり読み込まれます。\ ``flex_hartree_fock``\ または
      ``longitudinal_bond_channels``\ を使う計算ではアーカイブの収束の記録から、
      それ以外は\ ``unknown``\ （収束の情報は実行ログにあります）です。
      パラメータ点ごとに出力ディレクトリを分けてください。計算が失敗しても、
      以前の計算のステータスファイルはそのまま残ります。\ ``read_scf_status``\ は、
      ``solver``\ 、\ ``residual_definition``\ 、\ ``eps``\ 、\ ``iteration_max``\ が入力と
      異なるステータスファイルを拒否し、\ ``flex_hartree_fock``\ または
      ``longitudinal_bond_channels``\ を使う計算ではアーカイブと食い違うものも拒否します。
      ``T``\ 、\ ``U``\ 、フィリングの変更は検出せず、通常の計算には照合できるアーカイブが
      ありません。収束した解が非因果的で物理的でないこともあり、そのときは
      ``meta["sigma_max_im_eigenvalue"]``\ が丸め誤差を超えて正になります（\ :ref:`flex_causality`\ を参照）。
      評価できなかった場合は NaN で、ファイルに記録がない場合このキーはありません。
    - **静的 RPA 極を越えた場合。** 収束したという状態は、その状態が安定であることを
      意味しません。最終反復が静的 RPA 極を越えたサイト上の FLEX 計算と、極のチェックを
      持つ\ ``hwave_sc``\ の計算は出力に印を付け（\ :ref:`bond_rpa_pole`\ ）、そのとき読み込み
      関数は\ ``meta["rpa_past_pole"] = True``\ と\ ``meta["rpa_pole"]``\ （チャネルごとの指標と
      その q）を設定します。\ ``read_pairing_eigenvalues``\ はチェックを持つすべての
      ``hwave_sc``\ の計算、\ ``read_pairing_gap``\ は\ ``gap_dynamic.npz``\ とスピン軌道の
      ``gap.npz``\ 、\ ``read_spin_charge``\ はサイト上の FLEX 計算、\ ``read_chiq``\ はスピン軌道の
      サイト上の FLEX 計算について設定します。ボンドの FLEX アーカイブの接頭辞付きのキーは
      ``meta``\ に読み込まず、\ ``read_scf_status``\ は極を報告せず、通常の RPA ソルバには
      チェックがありません。極より下の出力とこのチェック以前の出力にはこれらのキーは
      ありません。そのような点を\ :math:`T_c`\ や相境界の解析に使わないでください。
    - **コンパクトな FLEX アーカイブ。** 同一サイトのペア空間で解いた general FLEX の
      計算（\ :ref:`flex_pair_space`\ ）は、感受率を同一サイトのペアのブロックだけで
      書き出します（\ :ref:`rpa_chiq_pair_space`\ ）。このとき\ ``read_chi0q``\ はその
      ブロック（\ ``values``\ の形状は\ ``(nfreq, nq, n, n)``\ ）を返し、
      ``meta["chi_orbital_layout"] = "pairs"``\ 、\ ``meta["pair_index"]``\ （各行・列の
      軌道ペア）、\ ``meta["pair_site_labels"]``\ 、\ ``meta["pair_note"]``\ （ブロックの
      1行の説明）を設定し、\ ``nd``\ は\ :math:`|P|`\ です。\ ``read_spin_charge``\ は
      最初の3つのキーを持ちます。密度のペア\ :math:`(a, a)`\ は常にブロックに含まれるので、
      スピンと電荷の感受率、\ ``chi_peak``\ 、\ ``q_path``\ 、\ ``on_grid``\ 、スキャンは
      全レイアウトの場合と同じです。ブロックをゼロで埋めることはしません。4本の軌道脚を
      必要とする\ ``density_block``\ と\ ``chi0q``\ ・\ ``chiq``\ のエクスポートは、FLEX
      計算を\ ``[file.output] chi_full = true``\ でやり直すよう促して、コンパクトな
      アーカイブを拒否します（\ ``spin_charge``\ のエクスポートは動作します）。
    - **古いファイルと特別な計算。** 規約の情報を持たない古い H-wave のファイルは
      ヒントつきで拒否されます。\ ``legacy=True``\ を指定すると、明示した仮定のもとで
      読み込み、その仮定を\ ``meta["legacy_notes"]``\ に記録します。\ ``hwave_sc``\ が
      ``eigen_converged``\ を出力するようになる前（H-wave PR #316 より前）の固有値
      ファイルもこれに含まれます。その場合\ ``converged``\ は\ ``None``\ で、値は
      固有値ではなく、収束しなかったべき乗反復のノルムである可能性があります。
      IR 基底（\ ``matsubara_basis = "ir"``\ ）の計算は、密な形式の出力からのみ
      読み込めます。\ ``[mode.param] write_densified = true``\ を指定してください。
      ``[file.input] chi0q_init``\ から始めた RPA の計算では、保存された振動数の温度が
      記録されないため、\ ``freq.values``\ と\ ``freq.T``\ は\ ``None``\ です。
      ``freq.index``\ と\ ``freq.static_position``\ は有効です。その\ ``chi0q_init``\
      ファイルが\ ``nmat``\ を記録していない場合、振動数の数が\ ``[mode.param] Nmat``\ に
      等しいときにのみ（\ ``hwave_sc``\ と同じく）読み込み、それ以外は拒否します。
      ``read_scf_status``\ は\ ``legacy``\ 引数を取らず、現在の形式のファイルだけを
      読みます。\ ``legacy=True``\ が必要な FLEX のファイルは、それを受け付ける
      そのファイルの読み込み関数（例えばスキーマ 2 のボンドアーカイブでは
      ``read_bond_archive_summary``\ ）を示すヒントつきで拒否されます。
    - **hwave_sc のキーの大文字・小文字。** ``hwave_sc``\ 、\ ``hwave.results``\ 、
      ``hwave_tsweep``\ は\ ``[mode.param]``\ のキー\ ``CellShape``\ と\ ``SubShape``\ を
      大文字・小文字を区別せずに読みます（\ ``hwave_sc``\ と\ ``hwave_tsweep``\ は、
      どちらかを表記を変えて二度書いたファイルを拒否し、\ ``hwave_sc``\ の計算を読む
      ``hwave.results``\ も、入力ファイルを示す\ ``UnsupportedLayoutError``\ で拒否します）。\ ``hwave.results``\ の\ ``hwave_sc``\ 用の読み込み関数は
      ``[mode.param]``\ のキー\ ``T``\ と\ ``Nmat``\ を、\ ``hwave_sc``\ と同じくこの
      表記どおりに参照します（\ ``hwave_sc``\ は\ ``filling``\ も表記どおりに読み、
      ``hwave_tsweep``\ の事前検査も同様です）。
      表記の異なるこれらのキーは\ ``hwave_sc``\ 自身の参照と同じく使われず
      （\ ``hwave_sc``\ は警告を出します）、エラーで示されます。
      ソルバーのないモード（\ ``mode = "SC"``\ など。読むのは\ ``hwave_sc``\ だけです）
      では\ ``run.param``\ も同じ規則に従います（\ ``CellShape``\ と\ ``SubShape``\ は例外で、
      ``run.param``\ はどのモードでも大文字・小文字を区別しません）。ソルバーのモードでは、ソルバーと同じく
      大文字・小文字を区別しません。
      一つのキーを表記を変えて二度書いた入力（例えば\ ``T``\ と\ ``t``\ の両方）は、
      その最後のものだけを書いた入力と区別できません。そのような入力は避けてください。
      ``[eliashberg]``\ のキーは、\ ``hwave_sc``\ 、\ ``hwave.results``\ 、\ ``hwave_tsweep``\ の
      いずれも大文字・小文字を区別せずに読みます。\ ``hwave_tsweep``\ と、
      スピン軌道モード以外の\ ``hwave_sc``\ は、一つのキーを表記を変えて二度書いたテーブルを
      拒否します。このとき\ ``hwave.results``\ も、その計算の\ ``hwave_sc``\ の出力を読むことを
      ``UnsupportedLayoutError``\ で拒否します（ソルバー自身の出力は読めます）。スピン軌道モードの
      計算では、\ ``hwave_sc``\ と同じく最後のものを読み、ほかを
      ``run.meta["ignored_keys"]``\ に記録します。
      以前の版の\ ``hwave_sc``\ は、スピン軌道モード以外では小文字でない\ ``[eliashberg]``\ の
      キーの大部分を無視していましたが、\ ``hwave.results``\ はこれを適用します（出力ファイル名や
      ``frequency``\ など）。以前の版の計算を開く前に、TOML のそのようなキーを
      削除するかコメントにして、実際に行われた計算と一致させてください。

    **計算の検出と出力の一覧。** 次の例では、パラメータ掃引のパラメータ点ごとに
    ディレクトリが一つあります。ここでは\ ``tests/uhfk/CoulombIntra``\ を
    U = 4 と U = 8 で二つ複製し、それぞれで\ ``hwave input.toml``\ を実行したものです。
    ``old/U8``\ は\ ``sweep/U8``\ を複製して\ ``input.toml``\ を削除したものです。

    .. code-block:: python

       import json
       import hwave.results as hr

       for path in hr.find_runs("sweep"):     # sweep/U4/input.toml, sweep/U8/input.toml
           inv = hr.inventory(path)           # ヘッダとマーカーのみ、配列は読まない
           converged = inv.status.converged if inv.status else None
           print(path.parent.name, converged,
                 [(e.key, e.kind.kind if e.kind else None) for e in inv.entries])
           # U4 True [('eigen', 'uhfk_eigen'), ('energy', 'energy'),
           #          ('green', 'uhfk_green'), ('scf_status', 'scf_status')]
           with open(path.parent.name + "_inventory.json", "w") as fh:
               json.dump(inv.to_dict(), fh, indent=1, allow_nan=False)

       run = hr.discover_run("old/U8")        # 入力ファイルなし: 内容で検出
       print(run.config_source, run.mode, sorted(run.outputs))
       # none None ['eigen', 'energy', 'green', 'scf_status']
       print(hr.read_energy(run).total, hr.read_scf_status(run).converged)

       one = hr.open_output("old/U8/output/energy.dat")
       print(sorted(one.outputs))             # ['energy', 'scf_status']

    計算の検出と出力の一覧について知っておくべき点:

    - **ファイルの種類。** ``detect_kind``\ は\ ``FileKind``\ を返します。その
      ``kind``\ （種類）、対応する出力キー\ ``key``\ （\ ``run.outputs``\ と同じ）、
      ``producers``\ （この種類のファイルを書くプログラム: ``UHFr``\ 、\ ``UHFk``\ 、
      ``RPA``\ 、\ ``FLEX``\ 、\ ``hwave_sc``\ ）、\ ``format``\ （\ ``npz``\ 、
      ``npy``\ 、\ ``text``\ 、\ ``empty``\ 、\ ``binary``\ 、\ ``unreadable``\ の
      いずれか）、\ ``evidence``\ （判定を決めたメンバーまたは行）と\ ``meta``\ です。
      読むのは\ ``.npy``\ ヘッダ、アーカイブの 0 次元メンバー（4096 バイト以下の
      単純な bool・整数・実数・複素数・文字列のメンバーで、それぞれ最大 64 KiB）、
      テキストファイルの先頭 64 KiB だけです。配列は読み込まず、pickle も
      復元しません。ファイル名で種類やキーが決まることはありません。UHFr が eigen と
      fij のファイル名の前に付けるブロック接頭辞（\ ``sz-free_``\ 、\ ``spin-up_``\ 、
      ``spin-down_``\ 、\ ``Sz0_``\ ）は、手がかりとして\ ``meta["name_prefix"]``\ に
      記録されるだけです。各種類の規則は
      ``hr.kinds.KIND_SIGNATURES``\ に文章で書かれています。どの規則にも合わない
      内容は\ ``npz_unknown``\ または\ ``text_unknown``\ 、複数に合うものは
      ``ambiguous``\ （\ ``meta["matches"]``\ がそれらを示します）、\ ``.npy``\ ファイルは
      ``npy``\ （FLEX のボンドのサイドカーは、それを名指すアーカイブに属します）、
      読めないファイルは\ ``unreadable``\ 、\ ``npz_unreadable``\ 、
      ``npy_unreadable``\ のいずれかで\ ``meta["error"]``\ を持ちます。
      いくつかの種類は認識されてもキーを持ちません（\ ``key``\ が None）。内容から
      どの出力かがわからないか、まだ読み込み関数がないためです:

      - ``gap_text``\ : ``hwave_sc``\ のギャップのテキスト（\ ``gap.dat``\ ）と
        FLEX の実行中のボンドペアリングのギャップのテキスト
        （\ ``gap_bond_<eta>.dat``\ ）は同じ形式で、内容から区別できません。
      - ``index_value_text``\ : UHFr のグリーン関数または UHFk の\ ``onebodyg``\ の
        テキスト。
      - ``two_index_value_text``\ （UHFr の fij のテキスト）と\ ``uhfr_eigen``\
        （UHFr の eigen のアーカイブ）: 内容からは fij の出力であることも eigen の
        ブロックもわかりません。
      - ``flex_bond_pairing_gap``\ と\ ``flex_bond_pairing_eigenvalue``\ : FLEX の
        実行中のボンドペアリングのアーカイブ\ ``eliashberg_bond_<eta>.npz``\ と
        固有値ファイル\ ``eigenvalue_bond_<eta>.dat``\ 。
      - ``sc_so_bond_gap``\ : ``hwave_sc``\ の静的なスピン軌道のボンドのギャップ
        （動的なものは\ ``sc_gap_dynamic``\ として読みます）。

      これらのファイルは\ ``inventory``\ に一覧され、検出でキーに対応づけられることは
      ありません。入力ファイルから開いた計算では、その設定によって対応づけられます。
      FLEX の実行中のボンドペアリングのファイルと\ ``sc_so_bond_gap``\ には、まだ
      読み込み関数がありません。
    - **出力ファイル一つ。** ``open_output(path, output_key=None)``\ はファイルを
      その内容の出力キーに対応づけます。\ ``output_key``\ が出力を指定するのは、
      内容から決まらない場合だけです: ``index_value_text``\ には\ ``"green"``\ または
      ``"onebodyg"``\ 、\ ``two_index_value_text``\ には\ ``"fij"``\ 、
      ``uhfr_eigen``\ には\ ``"eigen:sz-free"``\ 、\ ``"eigen:spin-up"``\ 、
      ``"eigen:spin-down"``\ のいずれか、\ ``gap_text``\ には\ ``"eliashberg:gap"``\ 。
      内容を上書きすることはなく、内容と矛盾するキーは拒否されます。入力ファイル
      （1 MiB 以下で TOML として解析でき\ ``[mode]``\ テーブルを持つテキスト。
      ヒント\ ``open_run``\ ）、ディレクトリ（ヒント\ ``discover_run``\ ）、内容から
      どの出力かわからないファイルも拒否されます。ファイルは与えられた名前のまま
      扱われます。シンボリックリンクは解決しないので、\ ``run.outputs``\ での名前は
      ``discover_run``\ や\ ``inventory``\ と同じです。隣にある通常ファイル
      （それぞれ 64 KiB 以下、サブディレクトリは除く）を内容で読んで計算の状態
      ファイルを探します。ちょうど一つなら\ ``outputs["scf_status"]``\ として付け、
      複数なら読み込み関数が\ ``AmbiguousRunError``\ を送出し、一つもなければ
      ``run.meta["steps_unchecked"]``\ を設定します。ディレクトリを一覧できないとき、
      または他のファイルが 1000 を超えるときは状態ファイルを使いません。
      ``run.meta["sibling_search"]``\ が\ ``"unlisted"``\ または\ ``"incomplete"``\ と
      なり、\ ``run.meta["problems"]``\ に理由が記録されます。\ ``run.meta``\ の形は
      下の\ ``discover_run``\ と同じです。この計算で読めるのは
      エネルギーファイルと状態ファイルで、他の読み込み関数、\ ``run.param``\ 、
      ``run.eliashberg``\ は\ ``MissingConfigError``\ を送出します。
    - **ディレクトリの検出。** ``discover_run(directory, input_file=None,
      base_dir=None)``\ は\ ``directory``\ を解決し（ディレクトリへのシンボリックリンクは
      たどり、壊れたリンクはエラー）、その直下の\ ``*.toml``\ ファイルをすべて
      読みます。入力ファイルとは、ソルバーと同じくこの表記どおりの\ ``[mode]``
      テーブルを持つものです（\ ``[Mode]``\ は無視され、その理由が記録されます）。
      入力ファイルが一つならその計算を開き（\ ``open_run``\ ）、二つ以上なら
      ``AmbiguousRunError``\ を送出します。\ ``input_file=``\ で一つを指定でき、
      そのパスは、書かれたとおり（与えられた\ ``directory``\ または解決後の
      ``directory``\ を通して字句的に。\ ``directory``\ の中のシンボリックリンクは
      リンクを通して読みます）か、解決した後に\ ``directory``\ の中になければ
      なりません。そうでなければ\ ``ValueError``\ です（他の入力は\ ``open_run``\ で
      開いてください）。このとき他の TOML ファイルは読みません。読めない、TOML または UTF-8 として正しくない、
      または 1 MiB を超える（このときは開きません）\ ``*.toml``\ ファイルは、入力で
      ありうるため、それを名指す\ ``UnsupportedLayoutError``\ で検出を止めます。
      修正するか\ ``input_file=``\ を指定してください。入力ファイルがなければ、
      ``directory``\ とその\ ``output``\ サブディレクトリ（既定の\ ``path_to_output``\ 。
      ディレクトリへのシンボリックリンクでもよいが、\ ``directory``\ 自身に解決される
      場合は除く。他のサブディレクトリには入りません）のすべての通常ファイルを
      内容で読みます。シンボリックリンクのファイルはリンクを通して読みます。
      種類がキーを持つファイルはそのキーの候補（\ ``run.candidates``\ ）となり、
      ``run.outputs``\ は候補がちょうど一つのキーを持ちます。候補が複数のキーを
      要求された読み込み関数は\ ``AmbiguousRunError``\ を送出します。
      ``run.meta``\ には\ ``searched_dirs``\ 、\ ``kinds``\ （\ ``{str(path): kind}``\ ）、
      ``unmapped``\ （種類がキーを持たないファイル）、\ ``ignored_toml``\ 、
      ``producers``\ （タプル）、\ ``producer_conflict``\ 、\ ``steps_unchecked``\
      （状態ファイルなし）が記録されます。\ ``producer_conflict``\ は診断用の
      メタデータです。ソルバー自身の出力\ ``energy``\ 、\ ``scf_status``\ 、
      ``print_check``\ 、\ ``eigen``\ 、\ ``green``\ に共通のプログラムがないときに
      設定され、これを理由に計算を拒否する読み込み関数はありません。読み込み関数が
      行う作成元の確認はより狭く、\ ``read_energy``\ が、計算の状態ファイルと作成元が
      矛盾するエネルギーファイルを拒否するだけです（"files from different runs"）。
    - **計算のツリー。** ``find_runs(root, recursive=True)``\ は\ ``root``\ 以下の
      入力ファイル（同じ規則）を整列して返します。\ ``root``\ はディレクトリへの
      シンボリックリンクでもかまいません。その下では、シンボリックリンクの
      ディレクトリには入らず（そのためリンクのループで探索は止まります）、
      シンボリックリンクの TOML ファイルはリンクを通して読みます。同じファイルに
      至るパスは一度だけ報告されます（シンボリックリンクでない最初のパス、なければ
      最初のリンク）。これは探索であって計算の選択ではありません。読めない、
      解析できない、または 1 MiB を超える TOML ファイルと、一覧できない
      サブディレクトリは WARNING で記録され（ロガー\ ``hwave.results.discovery``\ ）、
      飛ばされます。
    - **一覧（inventory）。** ``inventory(target, base_dir=None, input_file=None)``\ は
      ``Run``\ 、入力 TOML ファイル、ディレクトリ（\ ``discover_run``\ を通す）、
      またはファイル一つ（内容だけから一覧するので、読めないファイルも拒否されずに
      一覧されます）を受け付けます。\ ``entries``\ は計算の設定された出力（入力
      ファイルがなければすべての候補）、\ ``unclaimed``\ は調べたディレクトリの
      その他の通常ファイル（一覧した FLEX ボンドアーカイブのサイドカーを除く。
      ``open_output``\ の計算ではそのディレクトリのすべてのファイルで、状態ファイルの
      探索が読む 1000 個を超えても一覧します）です。入力ファイルでない
      ``*.toml``\ ファイルはファイル一つとして一覧され、その理由が\ ``info:``\ の
      問題として記録されます。
      各項目は大きさ、更新時刻、シンボリックリンクの先、種類、アーカイブの各メンバーの
      形と dtype（ヘッダから）、0 次元メンバー、FLEX ボンドのサイドカー、見つかった
      問題を持ちます。問題とは、設定された出力が書かれていない、別の出力や別の
      プログラムの内容、読めないまたは曖昧なファイル、サイドカーの欠落、計算の
      ディレクトリの外へのシンボリックリンク、読まなかった 0 次元メンバー、読んでいる
      間に変わったファイル（前後の大きさ・更新時刻・inode。ファイルはロックしません）
      です。問題は記録され、例外にはなりません。一覧は配列の本体を読みません
      （\ ``meta["payload_loaded"]``\ は False）。読むデータは 0 次元メンバー、各テキスト
      ファイルの先頭 64 KiB、状態ファイル、入力ファイルです。状態は、UHFr・UHFk の計算と、
      状態ファイルのある入力ファイルなしの計算では\ ``read_scf_status``\ で読みます。
      FLEX の計算では状態ファイルだけを読んで入力と照合します。アーカイブの収束記録は
      その軸を読むことになるため照合しません。このため
      ``status.meta["archives_unchecked"]``\ が True となり、\ ``meta["status_note"]``\ に
      その旨が書かれます。完全な照合は\ ``read_scf_status``\ が行います。状態ファイルの
      ない FLEX の計算、RPA の計算、ファイル一つにはここでの状態はありません
      （\ ``meta["status_note"]``\ が理由を示します）。状態の読み込み関数のエラーは
      ``status_error``\ に保持されます。
    - **一覧の形式。** ``inv.to_dict()``\ は一覧を JSON の型で、版つきの形式
      ``hwave-results-inventory``\ の版 1（\ ``hr.INVENTORY_SCHEMA``\ 、
      ``hr.INVENTORY_SCHEMA_VERSION``\ ）で
      返します。配置を変えると版を上げます。キーは次の順です:

      - ``schema``\ 、\ ``schema_version``\ 、\ ``reader_version``\ 、\ ``path_base``\ 。
      - ``run``\ （ファイル一つでは null）: ``input_path``\ 、\ ``mode``\ 、
        ``spin_orbital``\ 、\ ``config_source``\ （\ ``"toml"``\ または\ ``"none"``\ ）、
        ``base_dir_source``\ 、\ ``root``\ 、\ ``output_dir``\ 、\ ``outputs``\ （キー ->
        パス）、\ ``candidates``\ （キー -> パスのリスト。入力ファイルから開いた計算では
        空）、\ ``run_record_path``\ 、\ ``ignored_keys``\ 、
        ``producer_conflict``\ （リストまたは null）。
      - ``entries``\ と\ ``unclaimed``\ 、それぞれ次のもののリスト: ``key``\ 、
        ``path``\ 、\ ``outside_base``\ 、\ ``target``\ 、\ ``exists``\ 、\ ``size``\ 、
        ``mtime_ns``\ 、\ ``kind``\ （ない出力では null、それ以外は\ ``kind``\ 、
        ``key``\ 、\ ``producers``\ 、\ ``format``\ 、\ ``evidence``\ 、\ ``meta``\ ）、
        ``members``\ （名前 -> ``shape``\ 、\ ``dtype``\ 、\ ``structured``\ ）、
        ``scalars``\ 、\ ``sidecars``\ 、\ ``problems``\ 。
      - ``status``\ （null、または\ ``ScfStatus``\ のフィールド\ ``status``\ 、
        ``converged``\ 、\ ``residual``\ 、\ ``eps``\ 、\ ``iterations``\ 、
        ``iteration_max``\ 、\ ``residual_definition``\ 、\ ``source_kind``\ 、
        ``note``\ 、\ ``source``\ 、\ ``meta``\ 、続いて\ ``outside_base``\ ）。
      - ``status_error``\ 。
      - ``meta``\ : ``reader_version``\ 、\ ``payload_loaded``\ 、\ ``status_note``\ 、
        ``searched_dirs``\ （ファイルを一覧したディレクトリ）、\ ``unlisted_dirs``\
        （一覧できなかった調査ディレクトリ -> その理由。通常は空）。

      パスは文字列です。\ ``path_base``\ （計算のルート、またはファイル一つのときは
      そのディレクトリ）は絶対パスです。他のパスは、その中にあれば（シンボリック
      リンクを解決せず字句的に判定）\ ``path_base``\ からの POSIX 形式の相対パス、
      外にあれば絶対パスです。\ ``outside_base``\ はパスまたはそのリンク先が外にあるとき
      true です。自由記述のテキスト（問題、\ ``kind.meta``\ 、状態の記録、
      ``status_error``\ ）に現れる基準ディレクトリ内の絶対パスも同じ規則で書き換えます。
      入力の設定と実行記録は含みません。\ ``hr.to_jsonable(value)``\ は値を同じ方法で
      変換します: NaN と無限大は\ ``"nan"``\ 、\ ``"inf"``\ 、\ ``"-inf"``\ 、複素数は
      ``{"real": ..., "imag": ...}``\ 、バイト列は\ ``{"bytes_hex": ...}``\ 、numpy の
      スカラーはその Python の値、データクラスはそのフィールドの dict、マッピングの
      キーは\ ``str(key)``\ （\ ``str()``\ の後で等しくなる二つのキーは
      ``ValueError``\ ）、それ以外は\ ``{"unsupported": <型>, "repr": ...}``\ です。
      結果は\ ``json.dumps(..., allow_nan=False)``\ を通ります。
    - **入力ファイルのない計算。** 入力ファイルがない場合、ファイルはディレクトリと
      内容だけでまとめられ、H-wave の一度の実行から来たことは何も保証されません
      （\ ``run.meta["note"]``\ にその旨が書かれます）。同じディレクトリに以前の計算が
      残した状態ファイルは、今あるファイルの状態として扱われます。パラメータ点ごとに
      出力ディレクトリを一つにしてください。
    - **複数の計算の表。** ``scan``\ は多数の計算のパラメータと観測量を一つの表に
      読み込みます。 :doc:`results_scan` を参照してください。
    - **ギャップの点群分解。** ``gap_symmetry``\ は 1 軌道の\ ``hwave_sc``\ の
      ギャップの、C4v または C6v の既約表現ごとの重みを返します（群は利用者が選び、
      ハミルトニアンの対称性は検査しません）。 :doc:`results_symmetry` を参照して
      ください。
    - **計算の書き出し。** ``export``\ は一つの計算を ``metadata.json`` と
      ``arrays.npz``\ （ ``pip install "hwave[export]"`` があれば NetCDF にも）に
      書き出します。書式は文書化されていて、H-wave なしで numpy、json、xarray で
      読めます。 :doc:`results_export` を参照してください。
    - **スキャン表の書き出し。** ``export_scan``\ は ``scan`` の表を同じ書式で、
      float、bool、q の列と int64 に収まる int の列を配列に、その他の列を
      メタデータに書き出します。
      :ref:`results_export_scan` を参照してください。
    - **図。** ``plot_bands``\ 、 ``plot_chi_q``\ 、 ``plot_order``\ 、
      ``plot_gap``\ 、 ``plot_scan``\ は、バンド、感受率、秩序変数、ギャップ、
      スキャン表の列を matplotlib の図として描きます
      （ ``pip install "hwave[plot]"``\ ）。 :doc:`results_plots` を参照して
      ください。

- 初期状態の候補（プレビュー）

    ``python -m hwave.initial`` は UHFk の入力に対して初期状態の候補を用意して
    候補ごとに実行ディレクトリを作り、 ``hwave`` の実行後に結果を集めて順位を
    付けます（ ``prepare``, ``check``, ``collect``\ 。 ``python -m hwave.initial
    --help`` を参照）。 ``--tier small`` は、事前の常磁性 Hartree-Fock 計算から
    軌道のパターンと不安定性の行を加えます（ ``--para-check`` はその計算を一様な
    軌道占有からも始めます。 ``--stage0`` を付けるとその計算を別のジョブとして
    実行し、実行されるまで ``prepare`` は終了コード 3 で終わります）。
    完全な説明ができるまではプレビュー版です。詳しくは
    :doc:`initial_states` を参照してください。選ばれる状態は、試した候補の中で
    自由エネルギーが最も低いものであり、基底状態であることの証明ではありません。

- Official Page

    - `GitHubリポジトリ <https://github.com/issp-center-dev/H-wave>`_

    - `サンプル・チュートリアル <https://isspns-gitlab.issp.u-tokyo.ac.jp/hwave-dev/hwave-gallery>`_

- ダウンロード方法

    gitを利用できる場合は、以下のコマンドでH-waveをダウンロードすることができます。

    .. code-block:: bash

       $ git clone https://github.com/issp-center-dev/H-wave.git

- インストール方法

    - PyPI から

      H-wave は PyPI ソフトウェアリポジトリに登録されています。以下のコマンドで H-wave を
      インストールできます。

      .. code-block:: bash

        $ pip install hwave

    - ソースパッケージから

      H-wave のソースパッケージは配布サイトから取得できます。

      https://github.com/issp-center-dev/H-wave/releases

      また、git を用いて最新版を開発サイトからダウンロードできます。

      .. code-block:: bash

        $ git clone https://github.com/issp-center-dev/H-wave.git

      H-waveをダウンロード後、以下のコマンドを実行してインストールします。
      H-waveが利用するライブラリも必要に応じてインストールされます。

      .. code-block:: bash

        $ cd ./H-wave
        $ pip install .

- ディレクトリ構成

    ::

      .
      |-- LICENSE
      |-- README.md
      |-- pyproject.toml
      |-- docs/
      |   |-- en/
      |   |-- ja/
      |   |-- tutorial/
      |
      |-- src/
      |   |-- qlms.py
      |   |-- hwave/
      |       |-- __init__.py
      |       |-- qlms.py
      |       |-- dos.py
      |       |-- sc.py
      |       |-- qlmsio/
      |       |   |-- __init__.py
      |       |   |-- read_input.py
      |       |   |-- read_input_k.py
      |       |   |-- wan90.py
      |       |-- solver/
      |           |-- __init__.py
      |           |-- base.py
      |           |-- uhfr.py
      |           |-- uhfk.py
      |           |-- rpa.py
      |           |-- flex.py
      |           |-- perf.py
      |-- tests/
       
- 基本的な使用方法

  #. 入力ファイルの作成

     最初にH-wave用の入力ファイルを作成します。計算条件や入出力ファイル・ディレクトリなどの指定と、Hamiltonianの定義ファイルなどを作成する必要があります。
     後者は、`StdFaceライブラリ <https://github.com/issp-center-dev/StdFace>`_\ の利用が便利です。
     各ファイルの簡単な紹介はチュートリアルの章に記載されています。
     詳細についてはファイルフォーマットの章を参照してください。

  #. コマンドの実行

     入力ファイルのあるディレクトリで、以下のコマンドを実行することで、計算が行われます。

     .. code-block:: bash

        $ hwave input.toml

     または、

     .. code-block:: bash

        $ python3 path_to_H-wave/src/qlms.py input.toml

     計算終了後、計算結果が出力ディレクトリに出力されます。
     出力ファイルの詳細については、ファイルフォーマットの章を参照してください。

     また、本パッケージには後処理ツール\ ``hwave_dos``\ （状態密度）および
     ``hwave_sc``\ （Eliashberg方程式・超伝導解析）が含まれており、同じ入力ファイルを利用します。
     また、単独で動く変換ツール\ ``hwave_sigma_split total.npz out.npz ...``\ （位置引数で
     指定し、入力ファイルは使いません）は、FLEX の全自己エネルギーアーカイブを
     ``flex_hartree_fock = true``\ の計算が\ ``sigma_init``\ として受理する分割形式に変換します。

.. toctree::
   :hidden:

   initial_states
   results_scan
   results_symmetry
   results_export
   results_plots
