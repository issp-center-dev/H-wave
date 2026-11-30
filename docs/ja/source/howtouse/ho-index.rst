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
      sparse-ir 2.0 以降が必要です。\ ``pip install "hwave[ir]"``\ （または\
      ``pip install "sparse-ir>=2"``\ ）でインストールできます。未導入で\ ``"ir"``
      を指定した場合はインストール手順つきの明示エラーになります。）
    - threadpoolctl モジュール（任意。\ ``longitudinal_bond_channels``\ で
      ``fft_workers``\ を 2 以上にしたとき、ボンドチャネルのホスト側バッチ計算を
      スレッド並列化します。\ ``pip install "hwave[threads]"``\ （または\
      ``pip install threadpoolctl``\ ）でインストールできます。未導入の場合は
      警告を出して直列実行します。）

    なお、H-waveのUHFk、RPA、FLEXモードでは\ `numpy.fft <https://numpy.org/doc/stable/reference/generated/numpy.fft.fft.html>`_\ をFFT計算に利用しています。
    RPA・FLEX・動的Eliashbergソルバーの空間FFTは、オプトインの\ ``fft_workers``
    パラメータで並列FFTワーカーを指定した場合は\ `scipy.fft <https://docs.scipy.org/doc/scipy/reference/fft.html>`_\ に、
    GPU実行時は cuFFT に切り替わります。

- Python からの計算結果の読み込み

    ``hwave.results``\ パッケージを使うと、UHFr・UHFk の計算の出力ファイルを、
    その計算の入力 TOML ファイルを起点として Python から読み込めます。例:

    .. code-block:: python

       import hwave.results as hr

       run = hr.open_run("input.toml")
       status = hr.read_scf_status(run)   # 収束判定・残差・反復回数
       energy = hr.read_energy(run)

    各読み込み関数は出力ファイルに記録された規約の情報と計算設定を確認し、出力が存在しない、
    この計算で書かれたものではない、または未知の形式である場合には、推測せずに
    ヒントつきのエラーを送出します。関数と結果の型の説明は docstring
    （例: ``help(hr)``\ ）を参照してください。

    同じパッケージで RPA・FLEX の計算と\ ``hwave_sc``\ の出力も読み込めます。

    - RPA・FLEX の感受率: ``read_chi0q``\ と\ ``read_chiq``\ は保存された配列を、
      ``density_block``\ はその 2 つのスピンの密度-密度ブロックを、
      ``read_spin_charge``\ は一つの決まった規約（後述）でのスピン感受率と電荷感受率を
      返します。\ ``chi_peak``\ 、\ ``q_path``\ 、\ ``on_grid``\ は、それぞれ
      q についての静的なピーク、q 点の経路に沿った静的な値、q メッシュ上の値を与えます。
    - FLEX: ``read_flex_green``\ と\ ``read_flex_sigma``\ はグリーン関数と
      自己エネルギーを読み込み、\ ``read_bond_archive_summary``\ は
      ``longitudinal_bond``\ アーカイブの内容をヘッダから要約します。
      ``read_scf_status``\ と\ ``read_energy``\ も FLEX の計算に使えます。
    - ``hwave_sc``\ : ``read_pairing_eigenvalues``\ は固有値ファイルを、
      ``read_pairing_gap``\ はギャップ（\ ``gap.dat``\ 、オンサイトの相互作用の
      スピン軌道の計算では\ ``gap.npz``\ 、動的な計算では\ ``gap_dynamic.npz``\ ）を
      読み込みます。オフサイト（ボンド）のスピン軌道のギャップは読み込みません。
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
      静的な成分は\ ``freq.index == Nmat // 2``\ の位置にあり、位置 0 ではなく、
      ``matsubara_frequency``\ で範囲を選ぶとその位置は変わります。配列の添字には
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
      ``status``\ は\ ``"not_converged"``\ です。表の最大値ではありません（表の行には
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
      ありません。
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
    - **hwave_sc のキーの大文字・小文字。** ``hwave_sc``\ の読み込み関数は
      ``[mode.param]``\ のキー\ ``T``\ 、\ ``Nmat``\ 、\ ``CellShape``\ 、
      ``SubShape``\ を、\ ``hwave_sc``\ と同じくこの表記どおりに参照します。
      ``[eliashberg]``\ のキーも表記どおりに参照しますが、スピン軌道の計算では
      大文字・小文字を区別しません。表記の異なるキーは\ ``hwave_sc``\ と同じく
      使われず、\ ``run.meta["ignored_keys"]``\ に記録されるかエラーで示されます。
      ソルバーのないモード（\ ``mode = "SC"``\ など。読むのは\ ``hwave_sc``\ だけです）
      では\ ``run.param``\ も同じ規則に従います。ソルバーのモードでは、ソルバーと同じく
      大文字・小文字を区別しません。
      一つのキーを表記を変えて二度書いた入力（例えば\ ``T``\ と\ ``t``\ の両方）は、
      その最後のものだけを書いた入力と区別できません。そのような入力は避けてください。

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

        $ python3 path_to_H-wave/qlms.py input.toml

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
