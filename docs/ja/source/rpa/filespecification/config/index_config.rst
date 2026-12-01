.. highlight:: none

.. _Ch:Config_rpa:

環境設定ファイル
--------------------------------

このファイルでは、TOML形式でH-waveに関する環境を設定します。
本ファイルは以下の3つのセクションから構成されます。

1. ``mode``\ セクション: 計算モードに関する設定を指定するセクション。

2. ``log``\ セクション: 標準出力に関する設定を指定するセクション。

3. ``file``\ セクション: 入出力ファイルのパスなどを設定するセクションで、\ ``input`` , ``output``\ のサブセクションから構成される。

以下、ファイル例を記載します。

.. literalinclude:: ../../sample/input.toml


ファイル形式
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
TOML形式


パラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``mode``\ セクション
================================

``mode``\ テーブル自体に書くキーは\ ``mode``\ 、\ ``calc_scheme``\ 、\ ``calc_type``\ 、
``enable_spin_orbital``\ 、\ ``flag_fock``\ （選んだソルバーが対応しているもの。以下を参照）
だけで、名前は大文字・小文字も含めてこのとおりに書きます。それ以外のソルバーの
パラメータは\ ``mode.param``\ に書きます。\ ``mode``\ にそれ以外のキーや大文字・小文字の
異なるキーがある場合、また\ ``mode.param``\ にこれらのキー（大文字・小文字を問わない）や
入れ子の\ ``param``\ テーブルがある場合、\ ``hwave``\ はエラーで停止します。また、計算の
最後に、その計算で読まれなかった\ ``mode.param``\ のキー（綴りの誤りや、現在の設定では
効かないパラメータ）を警告します。

- ``mode``

  **形式 :** string型

  **説明 :** 計算モードを指定します。乱雑位相近似を利用する場合には\ ``"RPA"``\ を、ゆらぎ交換近似（FLEX）を利用する場合には\ ``"FLEX"``\ を記載します。

- ``enable_spin_orbital``

  **形式 :** bool型 (デフォルトは false。\ ``"true"``\ のように解釈できる文字列は
  警告付きで受け付け、解釈できない値はエラーになります)

  **説明 :** スピン軌道相互作用を有効にします。``true``\ にすると、Transfer項の軌道インデックスは
  インターリーブ規約で解釈されます。複合インデックスは\ :math:`2\alpha + s`\ （物理軌道インデックス
  :math:`\alpha`\ （0始まり）、スピンインデックス\ :math:`s \in \{0, 1\}`\ ）です。

  スピン軌道モードでは、幾何情報ファイル（``geom.dat``\ ）の\ ``Norbit``\ は
  スピン軌道の総数（= 物理軌道数 × 2 = Wannier90 の\ ``num_wann``\ ）を表し、
  UHFk と同じ規約です。

  .. note::

     **移行上の注意（RPA）：** スピン軌道入力の幾何\ ``Norbit``\ はスピン軌道数になりました。
     既存の RPA スピン軌道計算の\ ``geom.dat``\ の\ ``Norbit``\ は2倍にしてください。

  **FLEX（実験的機能）。** ``mode = "FLEX"``\ では、スピン軌道モードは
  ``calc_scheme = "general"``\ でのみ動作し、\ ``[mode.param]
  flex_hartree_fock = true``\ が必要です。1次は全スピン軌道密度の自己無撞着な
  Hartree-Fock 項、ゆらぎ部分は反対称化したスピンフル頂点による1つのチャネルで
  総和されます（:ref:`flex_spin_orbital`\ を参照）。この版での要件と制限:

  - ``longitudinal_bond_channels``\ なしでは、オンサイトおよびセル内（\ ``R = 0``\ ）の
    相互作用のみ（オフサイトの宣言は拒否されます）
  - ``longitudinal_bond_channels = true``\ に対応しています。すべての型のオフサイトの行を
    受け付け（複素数の係数は\ ``PairHop``\ のみ）、その交換をボンドチャネルの上で厳密に
    扱います。CPU で動作し（\ ``gpu = true``\ は WARNING 付きで無視、\ ``gpu_required =
    true``\ と\ ``longitudinal_bond_store = "device"``\ は拒否）、
    ``longitudinal_bond_output_full = true``\ では最終 Green 関数のスピン軌道ボンド
    アーカイブ（スキーマ 4）を書き出し（このとき\ ``[file.output] green``\ が必要。
    :ref:`flex_so_bond_archive`\ を参照）、プロセス内のペアリングは行わず
    （\ ``longitudinal_bond_pairing``\ は\ ``"none"``\ のみ）、すべての振動数を検査します
    （\ ``longitudinal_bond_guard_freqs = "static"``\ は拒否）。\ ``so_bond_layout``\ が
    レイアウトを選び、\ ``longitudinal_bond_memory_cap_gb``\ はスピン軌道での意味を
    持ちます。\ :ref:`flex_so_bond_tutorial`\ を参照
  - ``spinful_vertex_exchange``\ は\ ``true``\ （デフォルト）のままにする必要があります
  - 初期値の指定はできません。\ ``sigma_init``\ ・\ ``trans_mod``\ ・
    ``green_init``\ は拒否され、計算は裸の Hartree-Fock 状態から始まります
  - ``flex_hartree_fock``\ のその他の条件（一様松原格子、副格子なし、偶数の
    ``Nmat``\ ）も適用されます。Extern 場は受け付けます（物理軌道インデックスで書き、
    ``coeff_extern``\ 倍されます）
  - ``calc_scheme = "reduced"``\ はスピン軌道入力を拒否します
  - 静的な Eliashberg ソルバー（\ ``hwave_sc``\ ）は、\ ``longitudinal_bond_channels``\ を
    使わない計算の出力を\ ``[eliashberg] chi0q_mode = "flex"``\ で読みます
    （\ ``[file.output]``\ の\ ``chiq``\ ・\ ``chi0q``\ ・\ ``green``\ を指定してください）。
    :ref:`sc_spin_orbital`\ を参照。オンサイトの動的ソルバー（\ ``frequency =
    "dynamic"``\ ）もこれを読みます（\ :ref:`sc_spin_orbital_dynamic`\ を参照）。
    ``chi0q_mode = "flex"``\ では、\ ``longitudinal_bond_channels = true``\ の計算の出力は
    ``hwave_sc``\ が拒否します。そのような計算をフィリング指定で実行して得た
    ``green.npz``\ は、スピン軌道モードの静的なボンド経路で\ ``[eliashberg] bond_green``\ に
    指定して使います（\ :ref:`sc_so_bond_green`\ を参照）。\ ``hwave_sc``\ はそのボンドアーカイブを後の版で
    読みます。この版では、ソルバー側の
    読み込み処理が Python 関数\ ``hwave.solver.so_bond_archive.load_so_bond_archive``\ で
    読み、スクリプトでは\ ``numpy.load``\ で中身を見ます（\ :ref:`flex_so_bond_archive`\ を
    参照）。動的なボンド分解の経路と
    ``run_eliashberg = true``\ の\ ``hwave_tsweep``\ は引き続き
    ``enable_spin_orbital``\ を拒否します。FLEX のみの\ ``hwave_tsweep``\ は
    ``warm_start = false``\ で実行できます。

  **Eliashberg ソルバー。** ``hwave_sc``\ はスピン軌道模型の静的な線形化
  Eliashberg 方程式を、ひとつの\ :math:`2N \times 2N`\ ギャップ行列（\ ``pairing_type``\ なし）、
  オンサイトおよびセル内の相互作用、\ ``chi0q_mode = "calc"``\ ・\ ``"load"``\ ・\ ``"flex"``\ で
  解きます。適用範囲、出力、拒否される組み合わせは\ :ref:`sc_spin_orbital`\ に
  まとめています。\ ``frequency = "dynamic"``\ では振動数に依存するギャップを
  求めます（一様格子、\ ``chi0q_mode = "calc"``\ または\ ``"flex"``\ ）。
  :ref:`sc_spin_orbital_dynamic`\ を参照してください。

.. _rpa_calc_scheme_auto:

- ``calc_scheme``

  **形式 :** string型 (デフォルトは\ ``"auto"``)

  **説明 :** 軌道・スピンの取り扱い方を指定します。以下のいずれかの値をとります。

  - ``general``: 軌道とスピンを統一した一般化軌道として扱い、感受率行列は最も一般的な形式をとります。行列のサイズは\ :math:`N_\text{orb}^4 N_\text{spin}^4 N_k N_\omega`\ となります。

  - ``reduced``: 軌道とスピンを統一した一般化軌道として扱い、感受率行列は\ :math:`\alpha=\alpha^\prime`, :math:`\beta=\beta^\prime`\ のみ計算します。行列のサイズは\ :math:`N_\text{orb}^2 N_\text{spin}^2 N_k N_\omega`\ となります。二体相互作用は CoulombIntra, CoulombInter, Ising, Hund のみを考慮します。

  - ``auto``: 宣言された入力に対して結果が **厳密** になるようにスキームを選びます（厳密性が証明できる場合は\ ``reduced``\ を優先する「保守的な厳密選択」）。\ ``reduced``\ が保たれるのは、宣言された相互作用がすべて密度型のみの場合、または一体ハミルトニアン（``Transfer``\ 、有効な\ ``Extern``\ 、\ ``trans_mod`` / ``green_init``\ ）が軌道フレーバーを保存し、捨てられる cross 族の頂点セクターに到達できない場合に限られ、それ以外は\ ``general``\ が選ばれます。\ ``ring+ladder``\ 、\ ``Exchange``\ 、\ ``PairHop``\ は常に\ ``general``\ です。\ ``chi0q``\ のみを計算する場合は指定できません。判定結果は各出力ファイルの\ ``scheme_resolution``\ に記録されます（トークン一覧は\ ``chiq``\ 出力ファイルのページを参照）。

  .. note::

     **バージョン 2.0 / 1.0.x:** 1.0.x では軌道混成の有無によらず CoulombInter/Hund/Ising に対して\ ``reduced``\ が選ばれていましたが、混成のある多軌道模型ではこれは近似です（参照 2 軌道フィクスチャで相対 2.3e-4 / 3.3e-4 / 3.2e-4、RPA 不安定点近傍では上限なし）。2.0 以降はそのような入力は\ ``general``\ に昇格し、理由とコスト（``chiq``\ が 6 階になり、メモリ／計算量が\ :math:`(q,\omega)`\ あたり\ :math:`O(N_d^2)/O(N_d^3)`\ から\ :math:`O(N_d^4)/O(N_d^6)`\ に増える）を警告で示します。 **移行:** (1) 既存の後処理のために 1.0.x の挙動を保つには\ ``calc_scheme = "reduced"``\ を明示してください（その入力に対して近似であることを一度警告します）。(2) 4 階の密度チャネル読み出しを 6 階配置に対応させるには密度対スロット\ ``chiq[:, :, a, a, b, b]``\ （``numpy.einsum("kqaabb->kqab", chiq)``\ ）を取ります。\ ``reduced``\ が厳密だった場合はこれが 4 階配列と一致します。\ ``auto``\ の解決は計算開始時（``read_init``/``solve``\ ）であり構築時ではありません。\ ``RPA.preview_scheme()``\ で実行せずに判定を取得できます。

- ``calc_type``

  **形式 :** string型 （デフォルトは\ ``"ring"``\ ）

  **説明 :** 計算するRPAダイアグラムの種類を指定します。

  - ``ring``: 標準RPA（リングダイアグラムのみ）。縦感受率を計算します。

  - ``ring+ladder``: 標準RPAに加えて横（はしご）感受率\ :math:`\chi_{+-}(\mathbf{q})`\ も計算します。\ ``general``\ 計算スキームが必要です（自動選択されます）。詳細は\ :ref:`Ch:Algorithm`\ を参照してください。


``mode.param``\ セクション
================================

``mode.param``\ セクションでは計算用のパラメータを指定します。

- ``CellShape``

  **形式 :** int array型

  **説明 :** box の形状 Lx, Ly, Lz を指定します。 

- ``SubShape``

  **形式 :** int array型 (デフォルトは\ ``[`` Lx, Ly, Lz ``]``)

  **説明 :** 副格子の形状 Bx, By, Bz を指定します。

- ``T``

  **形式 :** float型 (デフォルトは0)

  **説明 :** 温度を指定します。0以上の値を指定してください。

- ``mu``

  **形式 :** float型 または None (デフォルトは None)

  **説明 :** 化学ポテンシャル\ :math:`\mu`\ の値を指定します。指定しない場合は、電子数の期待値が\ ``Ncond``\ になるように\ :math:`\mu`\ の値を計算します。\ ``mu``\ と\ ``Ncond``\ または\ ``filling``\ が同時に指定されている場合はエラーで終了します。

- ``Ncond``

  **形式 :** int型

  **説明 :** 伝導電子の数を指定します。1以上の値を指定してください。

- ``filling``

  **形式 :** float型

  **説明 :** 伝導電子の状態数に対する占有率を指定します。\ ``Ncond``\ と同時に指定されている場合はエラーで終了します。

- ``Ncond_round_mode``

  **形式 :** str型 (デフォルトは\ ``"strict"``)

  **説明 :** 温度T = 0の場合、\ ``filling``\ から計算される伝導電子数を整数値に丸める方法を指定します。以下のいずれかの値をとります。


     - ``as-is`` : 丸めを行いません。(戻り値は float型です)
     - ``round-up`` : 小数点以下を切り上げます。
     - ``round-down`` : 小数点以下を切り捨てます。
     - ``round-off`` : 小数点以下を四捨五入します。
     - ``round``  : 小数点以下を\ ``round``\ 関数で丸めます。0.5 は 0 に丸められるので注意。
     - ``strict`` : 整数でない場合はエラーで終了します。
     - ``exact`` : 整数でない場合は warning を表示し、\ ``round``\ で丸めた整数値を返します。

- ``Nmat``

  **形式 :** int型 (デフォルトは1024)

  **説明 :** 松原振動数のカットオフを指定します。1以上の偶数の値を指定してください。松原振動数の定義は以下の通りです。インデックス\ :math:`n`\ は 0〜``Nmat-1``\ の値を取ります。

      - Bosonの場合: :math:`\omega_n = \dfrac{2\pi (n-\texttt{Nmat}/2)}{\beta}`
      - Fermionの場合: :math:`\omega_n = \dfrac{\pi (2n+1-\texttt{Nmat})}{\beta}`

- ``coeff_tail``

  **形式 :** float型 (デフォルトは0.0)

  **説明 :** フーリエ変換の尾部の補正を行う際の、補正の大きさを指定します。
  対角化された一体Green関数に対して\ :math:`\texttt{coeff\_tail}/(i \omega_n)`\ を引き虚時間表示にフーリエ変換した後、:math:`-\beta/2\cdot\texttt{coeff\_tail}`\ を付加します。
  FLEXソルバーでは、裸の感受率\ :math:`\chi_0(q)`\ を計算する前に同じ尾部補正をドレスされたGreen関数に対して適用します。これにより\ ``coeff_tail``\ は物理的な結果を変えずに振動数和の収束を加速します（FLEXの自己エネルギー畳み込みは完全なGreen関数を用いるため影響を受けません）。
  バージョン 2.0 以降、感受率カーネルはバブルの\ :math:`\tau = 0`\ サンプルで
  Green 関数の等時刻不連続を復元します（tail 項がジャンプを担い、サンプル
  は両側分岐の平均）。これにより\ ``coeff_tail = 1.0``\ は
  :math:`O(1/N_{\rm mat}^2)`\ で収束します。以前の版はこの端点処理を欠いて
  おり、``coeff_tail``\ は収束を定数倍\ **遅く**\ していました（依然
  :math:`O(1/N_{\rm mat})`\ ）。この修正以前に非零の\ ``coeff_tail``\ で生成
  された結果は、同じ\ ``Nmat``\ の現行結果と比較できません。
  値は有限の実数でなければなりません（``NaN``\ や無限大は拒否されます）。
  推奨値は\ ``0.0``\ （無効）と\ ``1.0``\ （物理的な\ :math:`1/i\omega_n`\ 係数）
  のみです。中間の値は等時刻ジャンプを部分的にしか打ち消さず、
  :math:`O(1/N_{\rm mat})`\ のままで、``coeff_tail = 0.0``\ より収束が
  遅くなることもあります。
  非零の\ ``coeff_tail``\ で書き出された\ ``chi0q.npz``\ には端点処理を記録する
  マーカー\ ``tail_endpoint = "branch_mean_v1"``\ が付与されます。
  ``chi0q_init``\ および\ ``hwave_sc``\ の chi0q ローダーは、このマーカーを
  持たない非零 tail のファイル（修正以前に生成されたもの）を拒否します。
  修正前の誤差は配列自体からは検出できないため、該当するバブルはファイルを
  再利用せず再計算してください。

- ``spinful_vertex_exchange``

  **形式 :** bool型 (デフォルトは\ ``true``)

  **説明 :**
  スピンフル（``enable_spin_orbital``\ ）計算では感受率をひとつの
  バーテックステンソルで再帰的に足し上げます。バージョン 2.0 以降、この
  テンソルは反対称化された裸の粒子・正孔バーテックス（direct（ring）
  配線＋オンサイト相互作用の exchange 配線）です。exchange 部分は
  :math:`\chi(q)`\ のスピン反転ペア成分を補正するもので、非スピン軌道
  計算では\ ``calc_type = "ring+ladder"``\ が別途担う内容に対応します。
  これがないとスピン反転成分は相互作用の大きさによらず裸のバブルの
  ままになり、さらにスピンが保存しないため誤差が全成分に混入します。
  この構成は CoulombIntra・Exchange・PairLift について結合の1次まで
  厳密対角化と照合され、スピン保存極限では既存の transverse
  （ring+ladder）級数を再現することが確認されています。
  ``spinful_vertex_exchange = false``\ は修正前の ring のみの
  バーテックス（過去の結果の再現用）に戻します。オフサイト相互作用の
  exchange 配線は2つのフェルミオン運動量に依存するためこの再帰和では
  表現できず、（非スピン軌道の ladder と同様に）含まれません。

- ``orbital_site``

  **形式 :** 非負整数のリスト (デフォルトは指定なし)

  **説明 :**
  元の単位胞の各軌道がどのサイト（原子や分子）に属するかを指定します。
  同じラベルの軌道は同じサイトに属します。**スピン軌道モード
  （\ ``mode.enable_spin_orbital = true``\ ）ではこのキーは無視されます。**\ 値は読まれず
  （不正な値も無視されます）、WARNING が 1 回出て、\ ``R = 0``\ の行はすべて交換交差も含めて
  厳密に扱われます（\ :ref:`移行上の注意 <so_migration_note>`\ を参照）。以下の説明は
  非スピン軌道ソルバーについてのものです。\ ``hwave``\ （RPA、FLEX）と\ ``hwave_sc``\ が読み、UHF の
  ソルバーは使いません。

  ``R = 0``\ の二体項の行のうち、**異なる**\ サイトの軌道を結ぶもの（たとえば
  単位胞を共有する二量体の2つの分子間の相互作用）はサイト間の相互作用です。
  このキーを指定すると、そのような行は off-site の行と同じに扱われます。RPA の
  ring、FLEX の general（バーテックスと2次）、ボンド分解しない\ ``hwave_sc``\ の
  バーテックスでは、その密度（Hartree）部分だけが入り、交換の寄与は入りません
  （\ ``R != 0``\ のすべての行と同じです。issue #239）。
  密度部分を持たない種類の行は off-site の規則に従います。異なるサイト間の
  ``Exchange``\ と\ ``PairHop``\ は FLEX の general とボンド分解しない\ ``hwave_sc``\ の
  経路（\ ``bond_channels = false``\ ）では拒否され、\ ``PairHop``\ は RPA で警告と
  ともに除かれ、\ ``PairLift``\ は\ ``hwave_sc``\ で警告とともに除かれます。

  キーを指定しない場合は全軌道が1つのサイトにあるとみなされ、\ ``R = 0``\ の
  行はすべてオンサイト（Kanamori）として交換の寄与も含めて扱われます。これは
  1つの原子の軌道（\ ``U'``\ 、\ ``J``\ ）には正しい扱いですが、軌道が別々の
  サイトである場合には結果が単位胞の取り方に依存するため、キーがない場合は
  ``R = 0``\ の軌道間の行を挙げて警告します。原子の多軌道模型では全軌道を1つの
  サイトに宣言してください（例:\ ``orbital_site = [0, 0]``\ ）。

  影響を受けないもの: ボンド分解の経路（\ ``longitudinal_bond_channels``\ 、
  ``transverse_bond_channels``\ ）は、単位胞内のものも含めすべてのボンドの交換を
  分解して扱います。\ ``flex_hartree_fock``\ の Hartree-Fock 自己エネルギーは
  すべての行の交換を保持します。ボンド分解なしの\ ``calc_type = "ring+ladder"``\ は、
  異なるサイト間の行を拒否します。

- ``longitudinal_bond_channels``

  **形式 :** bool型 (デフォルトは\ ``false``)

  **説明 :**
  **実験的機能。** ``calc_type = "ring"``\ ・\ ``calc_scheme = "general"``
  （または\ ``"auto"``\ がそれに解決される場合）・スピンフリー系で、
  ボンド分解した縦方向（スピン・電荷）チャネルを有効にします
  （:ref:`rpa_longitudinal_bond`\ を参照）。標準の ring では省かれる
  オフサイト\ ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ 項の
  交換（Fock）交差をボンド拡張した対基底の上で取り込み、ドレスされた静的
  感受率を\ ``chiq``\ ファイルの\ ``longitudinal_bond_*``\ キーに書き
  出します。ファイル内の配列\ ``chiq``\ は上書きされず、標準の ring の
  結果のままです。少なくとも
  1つのオフサイト\ ``CoulombInter``/``Hund``/``Ising``/``Exchange``/``PairHop``\ シェルの宣言
  （係数ゼロの宣言も可）、実数の係数、偶数の\ ``Nmat``\ 、副格子なし、
  ``chi0q_init``\ なし、\ ``enable_spin_orbital``\ なしが必要で、
  オフサイトの\ ``PairHop``\ はボンドの成分のみを通じて入ります
  （:ref:`rpa_longitudinal_bond`\ を参照）。
  オフサイトの\ ``Exchange``\ はボンド（Fock）交差のみを通じて入り
  （Hartree 成分はありません）、スピン反転成分はこのチャネルではなく
  横チャネル（\ ``transverse_bond_channels``\ ）の扱いです。
  ``transverse_bond_channels = true``\ とは併用できません。
  ``mode = "FLEX"``\ では同じキーが Hartree-Fock FLEX の
  自己無撞着なボンド分解チャネルを有効にします（実験的機能。オフサイトの
  ``Exchange``\ や\ ``PairHop``\ もそこで受け付けられ、2次は厳密に組み立てられます。ボンドの
  スピン部分が SU(2) 対称でない場合は警告が出力されます。
  ``flex_hartree_fock = true``\ ・\ ``calc_scheme = "general"``\ ・
  スピンフリー系（または\ ``enable_spin_orbital = true``\ では
  :ref:`flex_so_bond_tutorial`\ のボンドチャネル付きスピン軌道 FLEX を選び、そこでは
  以下の GPU・ペアリングのオプションは使えず、アーカイブは
  :ref:`flex_so_bond_archive`\ のスピン軌道ボンドアーカイブです）・一様松原格子・
  副格子なし・偶数の\ ``Nmat``\ が必要。:ref:`flex_bond_hf`\ を参照）。\ ``longitudinal_bond_channels = true``\
  （\ ``flex_hartree_fock = true``\ が前提）かつ\ ``gpu = true``\ の場合、
  ドレッシング・有効相互作用・自己エネルギーの転送が GPU（CuPy）上で
  実行されます。ボンド配列はホストメモリに置かれ、振動数バッチを1つずつ
  転送します。バッチ幅はホスト側の上限とデバイスの空きメモリの両方に
  照らして選ばれます（``longitudinal_bond_freq_batch``\ を指定すると
  両方に優先します。詳細は同キーの項を参照）。結果は丸め誤差の範囲で
  CPU 実行と一致します。出力には\ ``longitudinal_bond_device``\ と
  ``longitudinal_bond_nb``\ が記録されます。以下のボンド関連の補助キーは
  同じ意味を持ち、\ ``longitudinal_bond_output_full``\ と
  ``longitudinal_bond_freq_batch``\ は FLEX 専用です。

- ``longitudinal_bond_max_shells``

  **形式 :** int型 (デフォルトは宣言された全オフサイトシェルを保持)

  **説明 :**
  最短のオフサイトシェルを\ ``longitudinal_bond_max_shells``\ 個だけ
  残します（1以上）。近似のためのパラメータでは **ありません** 。非零の
  係数が宣言されたシェルを落とす切り捨ては拒否されるため、落とせるのは
  係数ゼロで宣言されたシェルだけです。物理的な相互作用を除きたい場合は
  相互作用ファイルで係数をゼロにしてください。FLEX モードでオフサイトの
  ``Exchange``\ がある場合は、非零のオフサイト\ ``PairLift``\ 行の変位も厳密な
  2次に必要なため、残す必要があります。
  ``longitudinal_bond_channels = true``\ でない場合は警告付きで無視されます。

- ``longitudinal_bond_memory_cap_gb``

  **形式 :** float型 (デフォルトは\ ``8.0``\ 。\ ``enable_spin_orbital = true``\ の
  FLEX では、未指定は利用可能なホストメモリの\ ``0.8``\ 倍)

  **説明 :**
  ボンド分解した解法の **推定** ピークホスト（CPU）メモリの上限（2進 GiB。
  GPU メモリは対象外）です。推定値はログに出力され、上限を超える場合は
  高コストな計算の前に実行が拒否されます。拒否メッセージには推定値と
  その根拠となる配列形状が示されるので、物理メモリに余裕がある計算機では
  上限を引き上げて実行してください。\ ``longitudinal_bond_channels = true``
  でない場合は警告付きで無視されます。
  ``enable_spin_orbital = true``\ （FLEX）ではスピン軌道での意味を持ちます。未指定は
  利用可能なホストメモリの\ ``0.8``\ 倍、正の値はその GiB 数、\ ``0``\ は判定を無効に
  し（WARNING 付き）、負または有限でない値は拒否されます。
  :ref:`flex_so_bond_tutorial`\ を参照してください。

- ``longitudinal_bond_guard_freqs``

  **形式 :** str型 (デフォルトは\ ``"all"``)

  **説明 :**
  ボンド分解したドレッシングの条件数ガードが検査するボソン松原振動数を
  指定します。デフォルトの\ ``"all"``\ は全ての\ ``(nu, q)``\ 分母を
  特異値分解で検査し、特異または特異に近い場合は実行を拒否します
  （旧バージョンの挙動）。GPU 経路（\ ``gpu = true``\ ）では、\
  ``"all"``\ はもはや全てのブロックをホストで分解しません。各ブロックの
  条件数について、デバイス上でバッチ計算した厳密な両側バウンド（行列
  ノルム、残差付きの近似逆行列、数回のべき乗反復）を用い、バッチ最小値
  になり得るブロックのみを厳密に分解します。そのためガードの出力
  （最小値、その位置、拒否の判定）は全ブロック分解の場合と完全に一致
  しつつ、\ ``"all"``\ のコストはおよそ半減します（3 バンドの CuO2
  モデル、8x8、Nmat 2048 で A100 上で測定：以前は 1 反復あたり約 55 秒、
  現在は 23-31 秒、厳密分解されるブロックは 30-50 %\ 。\ ``"static"``\
  は約 9 秒）。出力には\ ``longitudinal_bond_guard_method``\ （\
  ``"svd"``\ / \ ``"interval"``\ ）と厳密分解のカウントが記録されます。
  CPU 経路は変更されません（\ ``"svd"``\ ）。\ ``"static"``\ はゼロ振動数のみを特異値分解で
  検査し、その他のスライスは解の残差
  ``||(1 -/+ chibar V) chi - chibar|| / max(1, ||chibar||) <= 1e-6``
  によってのみ検証します。これはガードの支配的な CPU コストを取り除く
  簡略化された診断であり（後方安定な解法は特異に近くても小さな残差で
  通過し得ます）、出力にも記録されます
  （``longitudinal_bond_guard_freqs``\ メンバー）。デフォルト値は
  ``gpu``\ に依存しません。\ ``longitudinal_bond_channels = true``
  でない場合は警告付きで無視されます。\ ``enable_spin_orbital = true``\ の FLEX では
  ``"all"``\ だけを受け付けます（スピン軌道のドレッシングはすべてのブロックを厳密に
  分解するため、\ ``"static"``\ は拒否されます）。\ :ref:`flex_so_bond_tutorial`\ を
  参照してください。

- ``longitudinal_bond_guard_exact``

  **形式 :** str型 (\ ``"decide"``\ または\ ``"always"``\ 、大文字小文字を
  区別しません。デフォルトは\ ``"decide"``)

  **説明 :**
  GPU 経路で\ ``longitudinal_bond_guard_freqs = "all"``\ の条件数ガードが
  ブロックを厳密に分解するタイミングを指定します。デフォルトの
  ``"decide"``\ では、デバイス上で計算したバウンドだけで全ブロックの
  合格が証明できる振動数バッチ（全ブロックのバウンドが有効で、スコアの
  下限の最小値が\ ``2 * longitudinal_bond_cond_tol``\ （に
  :math:`10^{-12}`\ 程度の丸め誤差の余裕を加えた値）を上回るもの）は、
  ブロックをホストに集めることも厳密な特異値分解を行うこともなく合格と
  します。それ以外のバッチは従来どおり厳密に分解するため、拒否、
  ``flex_guard_policy = "warn"``\ の記録、およびすべての判定は
  ``"always"``\ と同一であり、変わるのは反復ごとのログと記録される厳密分解のカウントだけです。ある写像の
  最小値を厳密に計算していない場合、\ ``guards:``\ 行には値の代わりに
  ``bond cond_min spin in bracket [low, up] (interval bound, no exact
  SVD; smallest upper end at flat index i)``\ が出力されます。厳密な
  最小値は\ ``[low, up]``\ の範囲にあり、\ ``i = l * nvol + q``\ は上限が
  最小となる（ボソン格子インデックス, :math:`q`\ 点）を平坦化した位置です。
  最後の写像になり得る写像（\ ``IterationMax``\ 回目の写像と、収束判定を
  満たし得る写像）では必ず厳密な分解を行うため、出力ファイルに書かれる
  ``longitudinal_bond_cond_min_s`` / ``_c``\ は常に厳密な値です。
  ``"always"``\ は全ての写像で厳密に分解します（旧バージョンの挙動）。
  CPU 経路、および\ ``longitudinal_bond_guard_freqs = "static"``\ では
  この設定は何も変えません。\ ``longitudinal_bond_channels = true``
  でない場合は警告付きで無視されます。

- ``longitudinal_bond_cond_tol``

  **形式 :** float型 (デフォルトは\ ``1e-3``)

  **説明 :**
  上記のガードがボンド分解した RPA 分母 :math:`1 \mp \bar\chi V`\ を
  判定する条件数の下限値です（有限かつ 0 < 値 < 1）。相対的な
  :math:`\sigma_{\min}/\sigma_{\max}`\ と絶対的な
  :math:`\sigma_{\min}/\max(1, \sigma_{\max})`\ の両方がこの値を
  上回る必要があります。両者の小さい方を、検査対象の振動数と
  :math:`q`\ 点について最小化した値が、反復ごとにログの\ ``guards:``
  行に出力され、出力ファイルにも記録される\ ``cond_min``
  （``longitudinal_bond_cond_min_s`` / ``_c``\ ）です。下限値自体も
  ``longitudinal_bond_cond_tol``\ として記録されます。意図的に厳しい
  領域を調べる場合にのみ引き下げてください。下限を下回った領域では
  ドレスされたバーテックスは増幅された丸め誤差に支配されます。
  ``longitudinal_bond_channels = true``\ でない場合は警告付きで
  無視されます。

- ``longitudinal_bond_half_grid``

  **形式 :** bool型 (デフォルトは\ ``false``\ 、FLEX モードのみ)

  **説明 :**
  ボンド分解 FLEX で、ボソン松原振動数のうち非負の半分だけを保存・
  ドレスします。ボンド写像のボソン量（バブル、ドレスされたスピン・電荷
  チャネル、有効相互作用、チャネル 0 への縮約）はすべて、同じ
  :math:`q`\ でボンドペア行列について
  :math:`X(q, \nu_l) = X(q, -\nu_l)^\dagger`\ を満たします。そこで
  ``true``\ のときはブロックストアに\ ``Nmat/2 + 1``\ 個の振動数
  :math:`\nu \ge 0`\ （ゼロ振動数と格子の最後のスロットを含む）だけを
  保持し、残りは読み出す場所（自己エネルギー、チャネル 0 の感受率、
  出力）で再構成します。結果は\ ``false``\ と丸め誤差の範囲（相対
  :math:`10^{-13}`\ 程度）で一致します。条件数ガードは引き続き全振動数を
  対象とします。\ :math:`-\nu`\ での分母は
  :math:`1 \mp \bar\chi(q, \nu)^\dagger V(q)`\ であり、その特異値は一般に
  :math:`+\nu`\ のものと異なるため、負の振動数は\ ``false``\ と同じ検査
  （条件数ガード、厳密な特異性の検査、\ ``longitudinal_bond_guard_freqs =
  "static"``\ では解の残差）で別に検査します。\ ``flex_guard_policy =
  "warn"``\ と\ ``"static"``\ では常にそうします。唯一の例外は、時間反転
  対称性のもとでの\ ``longitudinal_bond_guard_freqs = "all"``\ かつ
  ``flex_guard_policy = "refuse"``\ の場合です。バブルとバーテックスが
  :math:`\bar\chi(q)^T = \bar\chi(-q)`\ と :math:`V(q)^T = V(-q)`\ を満たす
  とき（実数のホッピングと相互作用。各写像で相対 :math:`10^{-12}`\ で
  検査します）、\ :math:`(q, -\nu)`\ の分母は :math:`(-q, \nu)`\ の分母の
  複素共役で同じスコアを持つので、負の振動数は改めて分解しません。最小
  スコアがしきい値に、この対称性の検査の許容誤差（相対 :math:`10^{-12}`\ ）で
  判別できる範囲より近いバッチは別に検査し、拒否は
  保存した違反ブロックの鏡像の位置で報告します。いずれの場合も判定
  （拒否・警告・通過）は\ ``false``\ と同じで、\ ``cond_min``\ （ログと
  ``longitudinal_bond_cond_min_s`` / ``_c``\ ）は全振動数についての最小値
  です。複数のブロックが違反する場合は、拒否が示す位置（最初に見つかった
  違反）と警告が示すブロック（振動数バッチとチャネルごとに一つ）が
  ``false``\ と異なることがあります。半分の格子のバッチはゼロ振動数から
  始まり、振動数のまとめ方が異なるためです。厳密に特異な分母はどちらでも
  拒否されますが、報告するバッチが異なることがあります。時間反転対称性がある場合、ボンドストアのメモリと、
  ガードを含むドレスの時間はおよそ半分になります。時間反転対称性が
  破れている場合もストアは半分になりますが、ドレスの節約は 2 割程度
  です。バブルと自己エネルギーの輸送は変わりません。ガードの統計
  （\ ``longitudinal_bond_guard_blocks_per_iteration``\ 、
  ``longitudinal_bond_guard_exact_blocks_*``\ ）は保存した振動数だけを
  数えます。このような出力には\ ``longitudinal_bond_half_grid = true``\ が
  記録されます。\ ``sigma_init``\ の種は
  :math:`\Sigma(k, -i\omega) = \Sigma(k, i\omega)^\dagger`\ を満たす
  必要があります。\ ``longitudinal_bond_output_full``\ では、計算中のメモリ上の
  動的バッファ（\ ``chi_s_w``\ 、\ ``chi_c_w``\ ）は保存した半分だけを保持し、
  結果の出力時に全振動数へ展開されます。ディスクに書き出すアーカイブは
  全振動数を保持するので、従来どおり\ ``hwave_sc``\ で読めます。
  プロセス内ペアリング（\ ``longitudinal_bond_pairing``\ ）も半分の格子で
  動作します。ペアリングバーテックスも同じ関係を満たすので、保存した
  振動数だけを再びドレスして足し合わせ、残りはカーネルで再構成します
  （IR フィットでは折り返して取り込みます）。ペアリングのために残す
  ストアの 2 つのスロット（バブルと、バーテックスを受け取るスロット）も
  半分になり、\ ``ND`` = 36、\ ``nvol`` = 1024、\ ``Nmat`` = 1024 では
  40.5 GiB が 20.3 GiB になります。ペアリングの結果は、バーテックスが
  ``false``\ と丸め誤差の範囲で一致し、固有値とギャップは固有値ソルバの
  収束の範囲で一致します。bool 値のみ受け付けます。
  ``[mode] enable_spin_orbital = true``\ の場合は拒否されます。
  ``longitudinal_bond_channels = true``\ でない場合は警告付きで無視されます。

- ``longitudinal_bond_store``

  **形式 :** 文字列型（\ ``"auto"``\ 、\ ``"host"``\ 、\ ``"device"``\ 。
  大文字・小文字を区別しません。デフォルトは\ ``"auto"``\ 、FLEX モードのみ）

  **説明 :**
  GPU 経路（\ ``gpu = true``\ ）で、ボンド分解 FLEX のブロックストアを
  どこに置くかを指定します。ストアは全振動数・全チャネル対のバブルと
  有効相互作用を保持します（\ ``longitudinal_bond_pairing``\ ではペアリング
  バーテックス用にもう 1 スロット、\ ``longitudinal_bond_output_full``\ では
  動的チャネル用にさらに 2 スロット）。ホストメモリに置くと、各反復で
  ストア全体がホストとデバイスの間を何度もコピーされます（バブルの
  ブロックの書き出し、振動数バッチの読み込み、有効相互作用の書き出しと
  再読み込み）。デバイスメモリに置くとこれらのコピーはなくなり、ホストに
  戻るのは小さな配列（チャネル 0 への縮約、静的スライス、自己エネルギー）
  だけになります。\ ``"auto"``\ （デフォルト）は、デバイスに収まるときは
  デバイスに、収まらないときはホストに置きます。\ ``"host"``\ は常に
  ホストに置きます（従来の動作）。\ ``"device"``\ は常にデバイスに置き、
  収まらない場合や GPU バックエンドが有効でない場合は拒否されます
  （\ ``gpu = false``\ の場合は入力の読み込み時に拒否されます）。

  判定には、ボンドゲートのデバイス側の表にストアを常駐行として加えた
  ものを使います。
  ``1.25 * (デバイス常駐行 + ストア + 最大のフェーズ) <= 0.9 *
  利用可能なデバイスメモリ``\ （最大のフェーズは振動数バッチでの
  ``max(bubble, dressing + guard, transport)``\ ）を満たせば収まると
  判定します。\ ``"auto"``\ では、ストアのためにバッチ幅が小さくなりすぎて
  バッチ化した解法がデバイスを使い切れなくならないよう、バッチ幅
  ``ceil(4096 / nvol)``\ （ホスト側の表が許す幅を上限とします）で判定します。
  ``"device"``\ ではバッチ幅 1 で収まれば足ります。
  ``longitudinal_bond_freq_batch``\ を指定した場合はその幅で判定します。
  ``longitudinal_bond_pairing``\ を指定した場合は、ホストのストアでは
  空いていたデバイスメモリを使うペアリングの再ドレス（ペアバブル
  ``norb^4 * nvol * Nmat * 16``\ バイトと振動数バッチ 2 つ分）も加えて
  判定します。自己無撞着計算の後、ペアリングカーネルの判定の前に
  ストアはデバイスメモリから外れます（バブルのスロットは解放し、
  2 つ目のペアリングチャネルがまだ使う場合はホストメモリへ移します。
  バーテックスのスロットはホストメモリへ移します）。そのため
  カーネルは引き続きブロックをデバイスに置けます。
  空きデバイスメモリを測る前に、メモリプールにキャッシュされたブロックを
  解放します。判定とその理由はデバイス側の表とともにログに出力されます。
  ストアの大きさは\ ``n_slots * Nmat_s * nvol * ND^2 * 16``\ バイトです。
  ここで\ ``Nmat_s = Nmat``\ （\ ``longitudinal_bond_half_grid = true``\ では
  ``Nmat/2 + 1``\ ）、\ ``ND = B * norb^2``\ 、\ ``n_slots``\ はペアリング
  なしで 1、ありで 2、\ ``longitudinal_bond_output_full``\ でさらに 2 を
  加えます。たとえば\ ``ND`` = 36、\ ``nvol`` = 1024、\ ``Nmat`` = 1024
  では 1 スロットが全振動数で 20.3 GiB、半分の格子で 10.1 GiB なので、
  シングレットのペアリング（2 スロット）が 40 GB のデバイスに収まるのは
  半分の格子の場合だけです。ストアをデバイスに置いても、ホストメモリの
  表（\ ``longitudinal_bond_memory_cap_gb``\ ）は減らしません。

  判定を通ってもデバイス上でのストアの確保がメモリ不足になった場合
  （断片化や他のプロセス）、\ ``"auto"``\ は警告を出し、ストアをホスト
  メモリに置き、ホスト用の振動数バッチで計算を続けます。この時点では
  まだ何も計算していません。\ ``"device"``\ はエラーで停止します。
  反復中のメモリ不足は再試行しません。ストアがデバイスにある場合、その
  メッセージは\ ``"host"``\ を勧めます。

  ホストメモリとデバイスメモリの間のストアのコピー（ホストのストアでは
  各反復、デバイスのストアではペアリングカーネルの前に 1 回）は、
  再利用する 1 つのページロック（ピン留め）されたステージングバッファ
  （最大 256 MiB。これより大きい振動数スライスは分けてコピーします）を
  通して分割して行います。このバッファの分だけホストメモリの使用量が
  増えます。16 MiB 以上のホスト側のコピー（各分割のホスト側のコピーと、
  ホストのストアのチャネル対ごとのストライド付きコピー）は最大 8 スレッド
  （プロセスが使える CPU 数まで）で行います（GPU 経路のみ。CPU での計算は従来どおり 1 スレッドでコピー
  します）。これらはすべて自動で行われ、設定するキーはありません。
  ピン留めバッファを確保できない場合（たとえばロックメモリの上限
  ``ulimit -l``\ による場合）は、そのコピーはステージングを使わない経路で
  行い、デバッグレベルのログにその旨を出力します。次のコピーでは再び
  確保を試みます。どちらの経路でもコピーされる値は同じです。

  結果について：変わるのはストアの置き場所だけで、演算は変わりません。
  同じ振動数バッチ（\ ``longitudinal_bond_freq_batch``\ を指定）では、
  デバイスのストアはホストのストアと同じ結果を、ビット単位で、または
  配置の異なる配列に対して GPU ライブラリが異なるカーネルを選んだ場合は
  丸め誤差の範囲で与えます。\ ``"auto"``\ では、デバイスのストアの方が
  振動数バッチが小さくなることがあり（ストアがバッチに使えたはずの
  デバイスメモリを使うため）、バッチ幅が異なると結果は丸め誤差の程度で
  変わります。CPU 経路は変わりません（ストアは常にホストメモリに
  あります）。\ ``longitudinal_bond_channels = true``\ でない場合は警告付きで
  無視されます。

- ``longitudinal_bond_pairing``

  **形式 :** str型 (``"none"``\ ・\ ``"singlet"``\ ・\ ``"triplet"``\ ・
  ``"both"``\ 。大文字小文字を区別しません。デフォルトは\ ``"none"``\ 。
  FLEXモードのみ)

  **説明 :**
  ``longitudinal_bond_channels = true``\ が前提です（このキー自体は
  それなしでは拒否されます。\ ``IterationMax = 0``\ の場合も同様）。
  FLEX の計算の最後で、自己エネルギーが使ったのと同じ\ ``S``\ ・
  ``C``\ ・ドレスされた\ ``chi_s``\ ・\ ``chi_c``\ から構築される、
  ボンド分解して振動数に依存する対形成バーテックスを用いて、線形化
  Eliashberg 方程式を解きます（下記の\ ``[eliashberg] bond_channels``
  のインプロセス版に相当します）。ソルバーの制御パラメータは同じ
  入力ファイルの\ ``[eliashberg]``\ テーブルから読み込まれます
  （省略可能。省略したキーは\ ``hwave_sc``\ と同じデフォルト値を
  取ります（\ ``solver_mode = "eigenvalue"``\ を含む）。
  ``pairing_type``\ はここでは拒否されます -- チャネルは
  代わりにこのキーで選択されます。\ ``gpu``\ は FLEX の計算に
  従います）。結果は\ ``eliashberg_bond_<type>.npz``\ ・
  ``gap_bond_<type>.dat``\ ・\ ``eigenvalue_bond_<type>.dat``
  （リクエストしたチャネルごと。\ ``[file.output]``\ の同名キーで
  ファイル名を指定します。下記参照）。対形成計算の失敗はログに
  記録され、該当チャネルの出力ファイルは単に書き出されません
  （FLEX の出力は先に書き出されるため、失われることはありません）。
  メモリについては\ :ref:`FLEX チュートリアルのボンド分解バーテックス
  によるペアリングの節 <flex_bond_pairing_tutorial>`\ を参照して
  ください。大規模な系では
  ``[eliashberg] matsubara_basis = "ir"``\ を設定してください。
  ボンド分解した対形成は\ ``norb``\ を制限しません。多軌道の結果の検証方法は
  :ref:`適用範囲の記述 <sc_bond_channels_static>`\ を参照してください（issue #239）。
  ペアリングと\ ``longitudinal_bond_half_grid = true``\ の併用に対応して
  います（そのキーを参照）。

- ``flex_hartree_fock``

  **形式 :** bool型 (デフォルトは\ ``false``\ 。FLEXモードのみ)

  **説明 :**
  **実験的機能。** 受理された **全て** の相互作用項（オンサイト・
  オフサイト）の自己無撞着な Hartree-Fock 自己エネルギー
  :math:`\Sigma_{\rm HF}[G]`\ を FLEX の自己エネルギーに加えます
  （:math:`\Sigma = \Sigma_{\rm HF} + \Sigma_{\rm fluct}`\ 。毎反復
  ドレスドグリーン関数から再計算。:ref:`flex_bond_hf`\ を参照）。
  スピンフリー系での\ ``calc_scheme = "general"``\ （\ ``enable_spin_orbital =
  true``\ の場合は、そのキーの項で説明するスピン軌道 FLEX）、一様松原格子
  （``matsubara_basis = "ir"``\ は拒否）、副格子なし、外場なし（スピン軌道モードでは受け付けます）、
  偶数の\ ``Nmat``\ が必要です。オフサイトの\ ``Exchange``\ や\ ``PairHop``\ は単独では拒否されます
  （Hartree 成分がないため、その1次だけが高次なしに入ることになるため）。
  ``longitudinal_bond_channels = true``\ と併用する場合は受け付けられます。
  ``gpu = true``\ は受理されます。
  単独では通常の FLEX の GPU 経路が使われ（下記\ ``gpu``\ を参照）、
  ``longitudinal_bond_channels = true``\ の場合は代わりに
  ``longitudinal_bond_channels``\ の項で説明するボンド分解した
  GPU 経路が使われます。
  ユーザー指定の平均場（``trans_mod`` / ``green_init``\ ）はバンドに
  折り込まれず、静的自己エネルギーの初期値として扱われます。
  ``sigma.npz``\ には\ ``sigma_static``\ ・\ ``sigma_fluct``\ ・
  ``sigma_convention = "split"``\ と来歴ブロックが追加され、
  ``sigma_init``\ には\ ``"split"``\ 形式のアーカイブのみが受理されます
  （``sigma_init``\ と\ ``hwave_sigma_split``\ を参照）。FLEX モードで
  ``longitudinal_bond_channels = true``\ とする場合は\ ``true``\ が必須
  です。\ ``false``\ では全ての出力が従来と同一です。

- ``flex_hf_density_tol``

  **形式 :** float型 (デフォルトは\ ``1e-8``\ 。FLEXモードのみ)

  **説明 :**
  等時刻密度のエルミート対称性 :math:`\rho_{ab}(r) =
  \rho_{ba}(-r)^{*}`\ に対する許容値で、相対 Frobenius 偏差として
  与えます（有限かつ正の数）。密度は常に対称成分に射影されますが、
  この値は射影前の偏差がどこまで許容されるかを決めます。偏差は反復
  ごとにログの\ ``guards:``\ 行に出力されます。大きな偏差はドレスド
  グリーン関数がエルミートな問題のものではないことを意味するため、
  引き上げる際は意図的に行ってください。\ ``flex_hartree_fock = true``
  でない場合は警告付きで無視されます。

- ``flex_guard_policy``

  **形式 :** str型 (``"refuse"``\ または\ ``"warn"``\ 。大文字小文字を
  区別しません。デフォルトは\ ``"refuse"``\ 。FLEXモードのみ)

  **説明 :**
  自己無撞着計算の **途中** でガードに違反した場合の扱いを指定します。
  デフォルトの\ ``"refuse"``\ は旧バージョンと同じく実行を停止します。
  ``"warn"``\ は違反を反復回数と発生箇所とともに記録して反復を継続
  します（密度については偏差と許容値、ボンドの条件数ガードについては
  チャネル・ボソン松原添字・\ :math:`q`\ 点・両方の条件数）。不安定性
  近傍を一時的に通過して回復するような強結合計算のためのオプションです。
  違反が減衰していくことをログの\ ``guards:``\ 行で確認してください
  （:ref:`flex_near_instability`\ を参照）。**最終状態** の検査には
  この設定は適用されません。最終状態の等時刻密度は
  ``flex_hf_density_tol``\ で拒否され、最後の写像がこの設定に頼って
  完了した場合も拒否されます。その状態は不安定領域を通過中なのではなく
  不安定領域の内部にあるためです。厳密に特異な連立方程式や非有限な値が
  生じた場合は、いずれの設定でも拒否されます。許容した違反の件数は
  ``flex_guard_violations``\ として\ ``flex_guard_policy``\ とともに
  出力に記録されます。これは反復の回数ではなく違反 **事象** の件数で、
  密度の検査については1反復につき1件、ボンドのガードについては該当する
  （チャネル, ボソン振動数, :math:`q`\ 点）ごとに1件を数えるため、1回の
  反復が複数件を寄与することがあります。\ ``flex_hartree_fock``\ または
  ``longitudinal_bond_channels``\ が\ ``true``\ でない場合は警告付きで
  無視されます。

- ``longitudinal_bond_output_full``

  **形式 :** bool型 (デフォルトは\ ``false``\ 。FLEXモードのみ)

  **説明 :**
  最後の SCF 写像のボンド分解した動的スピン・電荷感受率
  ``chi_s_w`` / ``chi_c_w``\ （ボソン振動数上の\ ``ndarray(l, q, I, J)``\ ）
  を、\ ``[file.output] longitudinal_bond``\ で指定した専用アーカイブ
  （デフォルト\ ``longitudinal_bond.npz``\ ）に書き出します。ボンド分解
  した解法の常駐メモリに\ ``(Nmat, nvol, ND, ND)``\ の複素バッファが2つ
  加わります（それ以外の常駐分は、バブルとそれを上書きする有効相互作用で
  1つ、\ ``longitudinal_bond_pairing``\ を使う場合は2つです）。
  アーカイブのサイズは書き出し前に
  ログに出力されます。\ ``longitudinal_bond_channels = true``\ でない
  場合は警告付きで無視されます。\ ``enable_spin_orbital = true``\ では代わりに
  スピン軌道ボンドアーカイブ（スキーマ 4）を書き出します。追加の感受率パス1回で
  求めた最終 Green 関数の\ :math:`\chi_B`\ 、ボンドバーテックス、それらの来歴を持ち、
  ``green.npz``\ を対となるファイルとします（\ ``[file.output] green``\ が必要）。
  ``IterationMax = 0``\ ではアーカイブは書き出されません。この版の\ ``hwave_sc``\ は
  このアーカイブを読みません（対となる\ ``green.npz``\ は\ ``[eliashberg] bond_green``\ で
  読みます。\ :ref:`sc_so_bond_green`\ を参照）。ソルバー側の読み込み処理は
  ``hwave.solver.so_bond_archive.load_so_bond_archive``\ で読み、スクリプトでは
  ``numpy.load``\ で中身を見ます。\ :ref:`flex_so_bond_archive`\ を参照してください。

- ``longitudinal_bond_output_layout``

  **形式 :** str型 (``"npz"``\ （デフォルト）または\ ``"sidecar"``\ 。
  大文字小文字を区別しません。FLEXモードのみ)

  **説明 :**
  動的ボンドアーカイブのディスク上のレイアウトです。\ ``"npz"``\ は
  ``chi_s_w`` / ``chi_c_w``\ を内部に含む単一ファイルを書き出します。
  ``"sidecar"``\ は、同じパスにインデックスファイル（2つのチャネル以外
  すべてに加え、\ ``bond_archive_layout``\ ・\ ``chi_s_w_file``\ ・
  ``chi_c_w_file``\ の各フィールド）を書き出し、各チャネルをその隣に
  素の\ ``.npy``\ ファイル（``<name>_chi_s_w.npy`` /
  ``<name>_chi_c_w.npy``\ ）として書き出します。後処理はこれらの
  ``.npy``\ ファイルをメモリマップし、振動数バッチを1つずつ読み込む
  ため、大きなチャネルメンバー全体がメモリに常駐することはありません。
  ``longitudinal_bond_output_full = true``\ のときにのみ意味を持ちます
  （それ以外ではアーカイブは書き出されません）。\ ``longitudinal_bond_output_full``\
  が false のまま\ ``"sidecar"``\ を指定した場合は警告付きで無視されます。
  ``enable_spin_orbital = true``\ では、サイドカーは\ ``<block>.<archive_nonce>.npy``\
  （\ ``chi_w``\ のブロックごとに1つ）で、未指定なら自動で選ばれます。\ ``chi_w``\ の
  メンバーが小配列の上限\ :math:`\min(1\,\mathrm{GiB}, \mathrm{cap}/8)`\ （cap は計算前のメモリ検査で決まった
  ホストのメモリ上限で、\ ``longitudinal_bond_memory_cap_gb``\ 、未指定なら利用可能なホスト
  メモリの 0.8 倍。上限なしでは 1 GiB）を超えなければ
  ``"npz"``\ 、超えれば\ ``"sidecar"``\ です（上限を超えるときの明示的な\ ``"npz"``\ は
  拒否されます）。\ ``longitudinal_bond_memory_cap_gb``\ が未指定だと、この選択はホストで
  利用可能なメモリによります。ホストによらないファイルにするには、このキーを明示して
  ください。\ :ref:`flex_so_bond_archive`\ を参照してください。

- ``longitudinal_bond_freq_batch``

  **形式 :** int型 (デフォルトは自動選択。\ ``enable_spin_orbital = true``\ では
  16、8、4、2、1 のうち上限に収まる最大の値。FLEXモードのみ)

  **説明 :**
  ボンド分解 FLEX が一度にドレスするボソン振動数の数（``[1, Nmat]``\ ）
  です。デフォルトでは推定ピークメモリが\ ``longitudinal_bond_memory_cap_gb``\
  以下（``gpu = true``\ の場合はデバイスの空きメモリ以下でもあること）に
  収まる最大のバッチが選ばれます。明示した値も同じ上限と照合されます
  （ホスト側の上限は常に、\ ``gpu = true``\ の場合はさらにボンド分解した
  解法の開始時に計測されるデバイスの空きメモリも対象になり、
  いずれかを超えると拒否されます）。
  ``longitudinal_bond_channels = true``\ でない場合は警告付きで無視されます。
  ``enable_spin_orbital = true``\ では、自動のバッチは 16、8、4、2、1 のうち
  （\ ``Nmat``\ を超えない範囲で）上限に収まる最大の値です。

- ``so_bond_layout``

  **形式 :** str型 (デフォルトは\ ``"auto"``\ 。FLEXモードのみ)

  **説明 :**
  ボンドチャネル付きスピン軌道 FLEX（\ ``enable_spin_orbital = true``\ かつ
  ``longitudinal_bond_channels = true``\ ）のボンドの量のレイアウトです。\ ``"auto"``\ は
  入力が\ :math:`S_z`\ を保存するときは\ :math:`S_z`\ でパックしたレイアウト、それ以外は
  密なレイアウトを使います。\ ``"dense"``\ は密なレイアウトを強制します。\ ``"sz_packed"``\ は
  強制できず、その他の値は拒否されます。大文字・小文字は区別しません。2つのスイッチが
  そろっていないときに指定すると、WARNING 付きで無視されます。
  :ref:`flex_so_bond_tutorial`\ を参照してください。

- ``flex_second_order``

  **形式 :** str型 (デフォルトは\ ``"local"``\ で、受け付けられる唯一の値です。
  FLEXモードで\ ``calc_scheme = "general"``\ の場合のみ)

  **説明 :**
  一般（フルバーテックス）経路における FLEX 有効相互作用の2次の項です。
  式は\ :ref:`flex_second_order_kernel`\ を参照してください。

  - ``"local"``\ （デフォルト）は厳密な **局所** 2次カーネルを構築します。
    オンサイト相互作用（:math:`R = 0`\ の\ ``CoulombIntra``\ ・
    ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・
    ``PairHop``\ ・\ ``PairLift``\ ）の2次を完全に含み、さらに
    オフサイト密度項（:math:`R \neq 0`\ の\ ``CoulombInter``\ ・
    ``Hund``\ ・\ ``Ising``\ ）の直接（バブル）スケルトンと、
    全てのオンサイト・オフサイト混合図（混合図ではオフサイト頂点は
    交差配置に入ります。\ :ref:`flex_second_order_kernel`\ を参照）を
    含みます。含まれない2次のクラスは **2つのオフサイト頂点** の交換
    スケルトンだけで、これは\ :math:`q`\ のみの頂点では表現できません。
    オフサイト相互作用について2次を完全に取り込むには、さらに
    ``longitudinal_bond_channels = true``\ が必要です。
  - ``"takimoto"``\ は **廃止** されており、起動時に\ ``"local"``\ を案内する
    メッセージとともに拒否されます。この値は Takimoto-Hotta-Ueda の式を
    選択するもので、その2次（二重計算の差し引き）の項
    :math:`-\tfrac{1}{4}(\hat{U}^s + \hat{U}^c)\,\bar\chi\,
    (\hat{U}^s + \hat{U}^c)`\ は多軌道・オフサイト相互作用に対して2次で
    厳密でなく、ring は保存近似にならない対の向きで縮約されていました
    （\ :ref:`flex_second_order_kernel`\ を参照）。これは H-wave 2.0.0 以前の
    カーネルであり、それらのリリースの結果を設定で再現することはもはや
    できません。再現が必要な場合は以前のリリースを使ってください。
    ``"takimoto"``\ で記録された\ ``sigma_init``\ の初期値ファイルは、警告付きで
    引き続き受け付けられます。通常の初期値の検査を通れば初期値としてのみ使われ、
    各反復は\ ``"local"``\ で計算されます（収束しない計算では結果が初期値に
    依存し得ます）。

  **適用範囲：** このキーが意味を持つのは\ ``mode = "FLEX"``\ かつ
  ``calc_scheme = "general"``\ の場合のみです。デフォルト値は FLEX が
  ``calc_scheme = "auto"``\ を解決した **後** に適用されるため、キーを
  指定しない限りどこでもエラーにはなりません。明示的に指定したキーを
  明示的な\ ``calc_scheme = "reduced"``\ と併用した場合は起動時に拒否
  されます。\ ``calc_scheme = "auto"``\ が宣言された相互作用に対して
  ``"reduced"``\ に解決される場合も、その解決結果を示すメッセージとともに
  拒否されます（明示的なキーが\ ``auto``\ を\ ``general``\ に昇格させる
  ことはありません）。値の誤りは適用範囲の判定より前に拒否されます。
  ``mode = "RPA"``\ では、明示的に指定しても FLEX 専用キーに対する
  通常の警告が1度出て無視されます。UHF ソルバーは黙って無視します。
  選択された値は起動時に1行ログ出力され、一般スキームの FLEX 計算の
  全ての出力アーカイブに記録されます（:ref:`出力ファイルの説明
  <rpa_chiq_provenance>`\ を参照）。

  **縮退した宣言：** ``"local"``\ では、\ ``CoulombInter``\ ・\ ``Hund``\ ・
  ``Ising``\ ・\ ``Exchange``\ ・\ ``PairHop``\ ・\ ``PairLift``\ の
  **オンサイト同一軌道** の行、すなわち\ ``rx = ry = rz = 0``\ かつ
  軌道添字が等しい（:math:`\alpha = \beta`\ ）行は起動時に拒否されます。
  このような行は二体項ではありません。一体のレベルシフト、実質的な
  ``CoulombIntra``\ 、あるいは恒等的にゼロのいずれかに帰着するためです。
  エラーメッセージは該当行と、その種類に対する
  等価な宣言を示します。メッセージに従って相互作用ファイルを書き直して
  ください。

  **計算コストとメモリ：** ``"local"``\ は2次の項を振動数のバッチで加算するため、
  この段階のピークは\ :math:`V_{\rm eff} + C/4 + F`\ です（:math:`C`\ は
  :math:`V_{\rm eff}`\ のサイズ、\ :math:`F`\ はコンパイル済みの小さな
  相互作用因子）。\ ``tests/sc/second_order_cost.py``\ （リポジトリのルートで実行）は、
  2軌道と3軌道の入力について\ :math:`V_{\rm eff}`\ の構築1回と FLEX の1反復の
  時間を計測します。

  **収束：** H-wave 2.0.0 以前（廃止された\ ``"takimoto"``\ カーネル）と比べて
  SCF の経路は変わり得ます。2軌道の自己無撞着
  テスト系（オンサイト\ :math:`U`\ ・\ :math:`U'`\ ・\ ``Hund``\ と
  オフサイト\ :math:`V`\ 、Anderson 混合）では両方のカーネルで反復回数は同じ
  （``flex_hartree_fock = true``\ なしで 9 回、ありで 11 回）でしたが、
  これは1例の観測であって保証ではありません。以前収束していた計算が
  収束しなくなった場合の対処は\ :ref:`FLEX チュートリアル
  <flex_second_order_tutorial>`\ を参照してください。

- ``matsubara_frequency``

  **形式 :** int型, list型, または str型 (デフォルトは\ ``"all"``)

  **説明 :** 感受率行列\ :math:`\chi(\vec{q})`\ を計算する松原振動数のインデックスを指定します。指定方法は以下のいずれかです。

     - 整数値 : 指定した松原振動数における値を計算します。
     - ``[ min, max (, step) ]`` : ``min``\ から\ ``max``\ まで\ ``step``\ おきに計算します。\ ``step``\ を省略した場合は\ ``step=1``\ として扱われます。
     - ``all`` : 全ての松原振動数での値を計算します。
     - ``center`` : ``Nmat/2``\ における値を計算します。
     - ``none`` : 計算しません。

  感受率行列\ :math:`\chi(\vec{q})`\ および既約感受率行列\ :math:`\chi_0(\vec{q})`\ をファイルに出力する場合、このパラメータで指定した松原振動数における値が出力されます。

- ``coeff_extern``

  **形式 :** float型 (デフォルトは0.0)

  **説明 :** 外場の係数\ :math:`h`\ を指定します。外場は\ :math:`\pm h H_{\alpha\beta}(r_{ij})`\ の形式で導入され、行列要素\ :math:`H_{\alpha\beta}(r_{ij})`\ の定義は相互作用入力ファイルで与えます。符号は\ :math:`+(-)`\ が spin up(down) です。

  デフォルトの 0.0 のままでは Extern ファイルは効きません。適用するには\ ``coeff_extern``\ （例えば 1.0）を指定してください。

  スピン軌道モード（\ ``enable_spin_orbital = true``\ 。RPA、Hartree-Fock FLEX、Eliashberg ソルバー\ ``hwave_sc``\ ）でも、Extern ファイルは物理軌道インデックス 1〜\ :math:`N_\text{orbital}`\ で書き、同じ符号の規則が適用されます。上向きスピンは +\ ``coeff_extern``\ ·\ :math:`H_{\alpha\beta}`\ 、下向きスピンは −\ ``coeff_extern``\ ·\ :math:`H_{\alpha\beta}`\ だけずれます。磁場はここ（Extern + ``coeff_extern``\ ）で与えるか、Transfer ファイルのオンサイト項として与えるかのどちらか一方にしてください。両方書くと足し合わされます。\ :doc:`../inputfiles/interaction`\ を参照してください。スピン軌道モードでは、有限の実数でない値（例えば\ ``true``\ や\ ``nan``\ ）はどのソルバーでも拒否されます。

- ``RndSeed``

  **形式 :** int型 (デフォルトは1234)

  **説明 :** 乱数のシード(種)を指定します。

- ``ene_cutoff``

  **形式 :** float型 (デフォルトは100.0)

  **説明 :** Fermi分布関数を計算する際に overflow を避けるため、\ :math:`e`\ の冪指数に対する上限を指定します。

- ``gpu``

  **形式 :** bool型 (デフォルトは false)

  **説明 :** ``true``\ にすると、計算の主要部（Green関数、感受率\ :math:`\chi_0(q)`\ のFFT、スピン展開、RPA方程式のバッチ解法。FLEXではSCFループ全体）を GPU（CuPy）で実行します。CuPy または CUDA デバイスが利用できない場合は、警告を出して CPU（numpy）実行に自動的にフォールバックします（結果は同一です）。CuPy は CUDA バージョンに合ったビルド済み wheel（CUDA 12.x なら\ ``pip install cupy-cuda12x``\ ）でのインストールを推奨します（`CuPyインストールガイド <https://docs.cupy.dev/en/stable/install.html>`_\ 参照）。\ ``flex_hartree_fock = true``\ を単独で指定した場合はこの通常の GPU 経路が使われます。\ ``longitudinal_bond_channels = true``\ （\ ``flex_hartree_fock = true``\ が前提）の場合は代わりに、上記の\ ``longitudinal_bond_channels``\ の項で説明するボンド分解した GPU 経路が使われます。

- ``fft_workers``

  **形式 :** int型 (デフォルトは 1)

  **説明 :** 空間FFTのワーカースレッド数を指定します（``scipy.fft``\ による並列化）。デフォルトの\ ``1``\ は従来どおりの直列 numpy で、並列化はオプトインです。``-1``\ で全コアを使用します。GPU 実行時は FFT とデバイス上の計算には使われません（例外は次の段落）。複数の計算を同時に実行する場合は小さめの値を指定してください。

  ``longitudinal_bond_channels``\ 使用時は、同じ値がボンドチャネルのホスト側バッチ計算（線形求解・条件数ガード・行列積。GPU 実行時のガードのホスト部分を含む）のスレッド数にも使われます。\ ``threadpoolctl``\ が必要で（\ ``pip install "hwave[threads]"``\ でインストールできます。無い場合は警告を出して直列実行）、結果は直列実行と丸め誤差の範囲で一致します。

- ``mixing_scheme``

  **形式 :** str型 (デフォルトは "linear"、FLEXモードのみ)

  **説明 :** FLEX の自己エネルギー更新方法を指定します。``"linear"``\ は従来の線形混合、``"anderson"``\ は Anderson 加速（直近の反復・残差履歴に基づく Pulay/DIIS 型の外挿）で、同じ固定点により少ない反復数で到達します。Anderson 加速は線形混合よりステップの不安定性に強いため、``Mix``\ をやや大きめ（例: 0.3--0.5）にしてさらに反復数を減らせる場合があります。履歴が退化した場合は自動的に線形ステップへフォールバックします。

- ``anderson_depth``

  **形式 :** int型 (デフォルトは 5、FLEXモードのみ)

  **説明 :** Anderson 加速の履歴の深さを指定します。メモリは自己エネルギーサイズの配列\ :math:`2m`\ 本分増加します（GPU実行時はデバイス上に保持）。

- ``flex_sigma_hermitian_projection``

  **形式 :** bool型 (デフォルトは true、FLEXモードのみ)

  **説明 :** SCF ループで自己エネルギーを更新するたびに（線形混合・Anderson 加速、\ ``flex_hartree_fock``\ の有無によらず）、また\ ``sigma_init``\ の初期値に対して、\ :math:`\Sigma(\mathbf{k}, i\omega_n) = \Sigma(\mathbf{k}, -i\omega_n)^\dagger`\ を満たす部分へ射影します（各\ :math:`\mathbf{k}`\ で\ :math:`\Sigma \leftarrow [\Sigma(i\omega_n) + \Sigma(-i\omega_n)^\dagger]/2`\ 、一様格子でも IR ノード上でも）。この関係はエルミートな問題の自己エネルギーで厳密に成り立ち、FLEX の写像もこれを保つため、既に対称な計算は丸め誤差の範囲でしか変わりません。射影がないと、裸の Stoner 不安定性を超えたコールドスタートで\ ``sigma.npz``\ にゆっくり減衰する非対称な残差が残るか、他に何の兆候もなく、対称性の破れた非因果的な解（エルミートな問題の自己エネルギーではない）に収束することがあり、\ ``flex_hartree_fock = true``\ の計算はそのようなアーカイブを\ ``sigma_init``\ として拒否します。\ ``false``\ で射影しない従来の更新に戻り、最終的な相対偏差が\ :math:`10^{-6}`\ を超えると終了時に警告します。射影なしで（以前のバージョンを含む）書き出したアーカイブは\ ``hwave_sigma_split --check sigma.npz``\ で確認できます。


.. _eliashberg_bond_dynamic_config:

``eliashberg``\ セクション
================================

このセクションは\ ``hwave_sc``\ （線形化 Eliashberg 方程式ソルバー）が
読み込みます。下記で「インプロセス」と記した2つのキーは、
``[mode.param] longitudinal_bond_pairing``\ （前述）がそれを要求する
場合に\ ``hwave``\ 自身も読み込みます。ここではボンド分解した
**動的** ペアリング経路に固有のキーのみを説明します。\ ``[eliashberg]``
テーブルの全体（``frequency``\ ・\ ``pairing_type``\ ・\ ``solver_mode``\ ・
``matsubara_basis``\ ・\ ``ir_tol``\ ・\ ``ir_wmax``\ など）は
:ref:`Eliashberg ソルバーのチュートリアルの動的振動数の節
<sc_dynamic_frequency>`\ で説明しています。スピン軌道の経路（静的・動的）の
2つのキー（\ ``flex_chiq``\ と\ ``flex_chi0q``\ ）を先に示します。どちらも静的な経路
（\ ``frequency = "static"``\ ）と動的な経路（\ ``frequency = "dynamic"``\ ）の両方が
``chi0q_mode = "flex"``\ のときに読みます。動的な経路のピークメモリの見積もりは
``[eliashberg] mem_limit_gb``\ と比較されます
（:ref:`sc_spin_orbital_dynamic_memory`\ を参照）。

- ``flex_chiq``

  **型 :**
  文字列（デフォルト値は\ ``"chiq.npz"``\ 。\ ``[mode] enable_spin_orbital = true``\ の
  ``hwave_sc``\ のみ）

  **説明 :**
  ``chi0q_mode = "flex"``\ のとき、スピン軌道 FLEX が出力したスピンフル感受率
  :math:`\chi`\ のアーカイブ（その計算の\ ``[file.output] chiq``\ ）。
  ``[file.input] path_to_flex_output``\ （なければ\ ``[file.output]
  path_to_output``\ ）から読みます。キーの大文字・小文字は区別しません。アーカイブは
  スピン軌道のタグ（\ ``chi_convention = "spin_orbital"``\ 、\ ``index_convention =
  "spin_block"``\ ）をもつ必要があり、非スピン軌道や\ ``calc_scheme = "reduced"``\ の
  計算の出力は拒否します。\ ``scf_converged = false``\ を記録した FLEX の出力では
  WARNING を出します。スピン軌道モードでは\ ``flex_chi_s``\ ・\ ``flex_chi_c``\ は
  拒否します。\ :ref:`sc_spin_orbital`\ を参照。

- ``flex_chi0q``

  **型 :**
  文字列（デフォルト値は\ ``"chi0q.npz"``\ 。\ ``[mode] enable_spin_orbital = true``\ の
  ``hwave_sc``\ のみ）

  **説明 :**
  ``chi0q_mode = "flex"``\ のとき、同じ FLEX 計算の\ :math:`\chi_0`\ のアーカイブ
  （その計算の\ ``[file.output] chi0q``\ ）。必須で、ない場合は拒否します。この入力の
  頂点が保存された\ :math:`\chi`\ を再現することの確認に使い、一致しない場合は
  拒否します。キーの大文字・小文字は区別しません。

- ``bond_channels``

  **形式 :** bool型 (デフォルトは\ ``false``\ 。後処理の\ ``hwave_sc``
  のみ)

  **説明 :**
  ``frequency = "dynamic"``\ と\ ``chi0q_mode = "flex"``\ とともに指定すると、
  オンサイトの動的対形成カーネルの代わりにボンド分解したものを使います。
  対形成バーテックスは、FLEX 計算のボンド分解した動的感受率
  （``S_bond``\ ・\ ``C_bond``\ とボンド分解した\ ``chi_s_w`` /
  ``chi_c_w``\ ）から構築され、\ ``chiq_s.npz`` / ``chiq_c.npz``\ は
  使われません。生成元の FLEX 計算は\ ``longitudinal_bond_channels =
  true``\ **かつ**\ ``longitudinal_bond_output_full = true``\ を、
  アーカイブスキーマ3を書き出すバージョンで実行している必要があります
  （``file.output``\ の\ ``longitudinal_bond``\ の説明と
  :ref:`アーカイブの出力リファレンス <subsec:chiq_rpa>`\ を参照）。
  スキーマ2のアーカイブは、宣言されたオフサイト相互作用が実行時の格子上で
  :math:`R \to -R`\ について対称な場合にのみ受け付けられます。
  古いスキーマ1のアーカイブは再計算を求めるメッセージとともに拒否
  されます。\ ``bond_green`` / ``bond_max_shells``\ （Green 関数と
  ボンドトポロジーはこれらの静的ボンド経路のキーではなく
  ``path_to_flex_output``\ とアーカイブから取得されます）、および
  ``zero_chi_s`` / ``zero_chi_c``\ （ボンド経路では未実装）と
  同時に指定すると拒否されます。オンサイトの動的経路と同様、
  ``hwave_sc``\ の1回の実行につき1つの\ ``pairing_type``\ （``"singlet"``
  または\ ``"triplet"``\ ）のみを解きます。2つ目のチャネルは
  それぞれ独自の\ ``path_to_output``\ を持つ別の実行になります。
  メモリモデル・sparse-ir 依存・具体例は\ :ref:`FLEX チュートリアルの
  ボンド分解バーテックスによるペアリングの節
  <flex_bond_pairing_tutorial>`\ を参照してください。ボンド分解した
  対形成は\ ``norb``\ を制限しません。多軌道の結果の検証方法は
  :ref:`適用範囲の記述 <sc_bond_channels_static>`\ を参照してください（issue #239）。

  ``frequency = "static"``\ （デフォルト）では、このキーは静的なボンド
  分解経路を選択します（\ :ref:`Eliashberg ソルバーのチュートリアル
  <sc_bond_channels_static>`\ を参照）。\ ``hwave_sc``\ が Green 関数
  （裸の Green 関数、または\ ``bond_green``\ で指定したファイル）から
  ボンド分解したバブルを自ら構築し、ボンドトポロジー・ボンド分解した
  スピン/電荷バーテックス・対形成カーネルには、FLEX のボンドゲートおよび
  上記の動的経路と同じものを用います。オフサイトの\ ``CoulombInter``\ ・
  ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・\ ``PairHop``\ の行は
  すべてボンド分解されます。\ ``bond_max_shells``\ はオフサイトのシェルを
  その数だけ残し、宣言された非ゼロの係数を落とすことになるカットオフは
  拒否します。軌道とそれ自身の間の\ ``R = 0``\ の\ ``CoulombInter``\ の行
  （非ゼロ）は拒否されます（\ ``CoulombIntra``\ として宣言してください）。
  静的経路は\ ``norb``\ を制限しません（issue #239 以前は単一軌道のみ）。

  スピン軌道モード（\ ``[mode] enable_spin_orbital = true``\ ）では、\ ``bond_green``\ は
  ``[mode.param] longitudinal_bond_channels = true``\ のスピン軌道 FLEX の
  ``green.npz``\ を指定します。パスは\ ``path_to_input``\ とも\ ``path_to_flex_output``\ とも
  結合されず、そのまま使われます。相対パスは作業ディレクトリ基準です。その FLEX は
  フィリング指定（\ ``filling``\ を指定し、\ ``mu``\ は指定しない。μ 固定の計算の
  Green 関数は、記録された状態がこの計算と異なるため拒否されます）で、この計算と
  同一の状態点で実行したものでなければなりません。\ ``Nmat``\ 、\ ``T``\ 、
  ``filling``\ 、バンド、相互作用の行、宣言されたボンドトポロジー（結合ゼロで宣言した
  行も数えます）が同じであることが必要です。\ ``bond_max_shells``\ は、解決された
  ボンドチャネルが一致する限り、FLEX の\ ``longitudinal_bond_max_shells``\ と異なっても
  かまいません。入力が\ :math:`S_z`\ を保存するとき、ファイルの Green 関数のスピン
  非対角の部分は、最大要素に対して\ :math:`10^{-12}`\ までなら WARNING を出して
  射影で取り除き、それより大きければ拒否します。ファイルの Green 関数は、ボンドの
  バブルとギャップ方程式の対の伝播関数の両方でバンドの Green 関数を置き換えます。
  ``bond_coeff_tail``\ はその Green 関数には適用しません（\ ``bond_coeff_tail_applied =
  0.0``\ 。ゼロでない値を明示すると WARNING）。そのため固有値を\ ``Nmat``\ に対して
  確かめてください。スピン軌道モードでは、\ ``frequency = "dynamic"``\ の
  ``bond_channels = true``\ は\ ``bond_green``\ の有無によらず拒否されます。
  :ref:`sc_so_bond_green`\ を参照してください。

  ``bond_channels = false``\ の場合（静的・動的とも）、オフサイトの行は RPA の
  ring や FLEX の general と同じく密度（Hartree）部分だけを持ちます。その交換
  （Fock）の寄与は q だけのバーテックスに厳密な置き場所がないため含まれません
  （以前の版では近似的にバーテックスへつぶして含めていました。issue #239）。
  オフサイトの軌道間の\ ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ は1回の
  WARNING で示され、密度部分を持たないオフサイトの\ ``Exchange``\ ・\ ``PairHop``\
  は拒否されます。\ ``bond_channels = true``\ はすべてのオフサイトの行をその
  ボンド上で厳密に扱います。

- ``flex_bond_archive``

  **形式 :** str型 (デフォルトは\ ``"longitudinal_bond.npz"``\ 。
  後処理のみ)

  **説明 :**
  ``bond_channels = true``\ の動的経路が読み込むボンドアーカイブの
  ファイル名です。相対パスは\ ``[file.input] path_to_flex_output``
  と結合されます。絶対パスはそのまま使われます
  （これに対し\ ``bond_green``\ は\ ``path_to_flex_output``\ とは結合されず、
  そのまま使われます。相対パスは作業ディレクトリ基準です）。
  ``[file.input.interaction]``\ の相互作用ファイルは、アーカイブを書き出した
  FLEX 計算のものでなければなりません。それらがアーカイブのチャネル上で与える
  ボンドバーテックスをアーカイブのものと照合し、異なる場合は拒否します
  （オフサイトの Exchange/PairHop の裸の対形成項はファイルから、揺らぎは
  アーカイブから読むためです）。FLEX 計算の\ ``longitudinal_bond_max_shells``\ を
  ここで指定する必要はありません。シェル数はアーカイブのチャネルから決まります。

- ``ir_fit_tol``

  **形式 :** float型 (デフォルトは\ ``0.5``\ 。両方の経路)

  **説明 :**
  ``matsubara_basis = "ir"``\ の場合、一様格子上のボンドバーテックスを
  IR 基底にフィットさせた際の、成分ごとの相対残差の拒否閾値です
  （各ボンドチャネルブロックのスピン・電荷それぞれの寄与について
  評価し、最大値を取ります）。残差が\ ``[0.1 * ir_fit_tol,
  ir_fit_tol)``\ の範囲にあれば警告のみです。\ ``ir_fit_tol = 0``
  は検査そのものを省略します（出力の残差は\ ``nan``\ になります）。
  実際の一様 FFT アーカイブでは、定数項を保持した場合
  （``ir_keep_static_chi = true``\ ）で成分ごとの残差は通常
  0.1〜0.2 程度です。\ ``ir_tol``\ とは独立です。

- ``parity_leakage_tol``

  **形式 :** float型 (デフォルトは未設定 -- 一様格子では\ ``1e-8``\ 、
  ``matsubara_basis = "ir"``\ では\ ``2e-2``\ に解決されます。両方の
  経路)

  **説明 :**
  ボンドカーネルが各回の求解の前に実行するパリティ交換確率の拒否
  閾値です（直接項のみのカーネルが物理的に正しいのは確定したパリティ
  部分空間上のみのため、この閾値を超える漏れは黙って解かず拒否
  します）。一様 FFT アーカイブの IR 表現はそれ自体が\ ``Nmat^-2``
  で減衰するパリティの非対称性を持ちます（単一バンドのテストフィク
  スチャで Nmat 64 / 128 においてそれぞれ 7.6e-3 / 1.3e-3 と実測）。
  これが IR のデフォルトが一様格子より緩い理由です。
  ``0.1 * parity_leakage_tol``\ を超える漏れは警告となり、実測値は
  出力に\ ``bond_parity_leakage``\ として記録されます。

- ``bond_memory_cap_gb``

  **形式 :** float型 (デフォルトは計測された空きホストメモリの
  80%。両方の経路)

  **説明 :**
  動的なボンド分解対形成ステップの推定ホストメモリの上限で、
  2進 GiB 単位です（既存の静的ボンド経路と同名のキーを、この経路の
  ホスト上限として再利用します。GPU メモリは対象外）。バーテックスの
  構築前と、カーネルの最大の配列を確保する前の2回にわたって照合
  されます。ストリーミング残留方式でも収まらない場合、実行
  （インプロセスの場合は該当チャネル）は完全なメモリテーブルと
  ともに拒否されます。インプロセスの場合はさらに、最初の FLEX
  写像の **前** にも1回照合が行われるため、長時間の FLEX 計算が
  事後の対形成ステップのメモリ確保失敗によって失われることは
  ありません。

**インプロセスの対形成**\ （``[mode.param] longitudinal_bond_pairing``\ 。
前述の\ ``mode.param``\ セクションを参照）: FLEX の入力で
``longitudinal_bond_pairing``\ を\ ``"none"``\ 以外にすると、同じ
入力ファイルの\ ``[eliashberg]``\ テーブルは省略可能で、FLEX の
計算の最後の対形成ステップを設定します。上記で「後処理のみ」と
記していない一般的なテーブルの各キー（``num_eigenvalues``\ ・
``max_iter``\ ・\ ``alpha``\ ・\ ``convergence_tol``\ ・
``spectral_shift``\ ・\ ``matsubara_basis``\ ・\ ``ir_tol``\ ・
``ir_wmax``\ ・\ ``ir_keep_static_chi``\ ・\ ``fft_workers``\ など）は
``hwave_sc``\ と全く同じデフォルト値を取ります。\ ``solver_mode``\ の既定も
``hwave_sc``\ と同じ\ ``"eigenvalue"``\ です（斥力的な模型の一重項カーネルは負の
支配的固有値を持ち、シフトなしのべき乗反復を破綻させるため）。収束しない
べき乗反復（\ ``solver_mode = "iteration"``\ 、オプトイン）は\ ``eigen_converged = false``\ と
固有値\ ``NaN``\ を記録します（Eliashberg チュートリアルの「固有値ソルバーの
収束」節を参照）。その場合も FLEX の実行自体は正常に終了します。
``eigenvalue_bond_<type>.dat``\ ではこの行は\ ``# eigen_converged=<true|false>``
（空白なし。静的な\ ``eigenvalue.dat``\ は\ ``# eigen_converged = ...``\ ）と書かれる
ので、空白に寛容な方法で判定してください。\ ``pairing_type``
は拒否されます（チャネルは\ ``longitudinal_bond_pairing``\ で
選択されます）。\ ``gpu`` / ``gpu_required``\ は無視されます
（カーネルは FLEX 計算自身のバックエンドで動作します）。
``bond_channels``\ ・\ ``chi0q_mode``\ ・\ ``frequency``\ ・
``flex_bond_archive``\ ・\ ``bond_green``\ ・\ ``bond_max_shells``
も無視されます（存在する場合は INFO ログに一覧が出力されます --
``hwave``\ と\ ``hwave_sc``\ で同じ入力ファイルを共有するのは
通常のワークフローであり、誤りではありません）。生成される
ファイルの\ ``[file.output]``\ キーは下記の\ ``file.output``
の項で説明します。


``log``\ セクション
================================

- ``print_level``

  **形式 :** int型 (デフォルトは1)

  **説明 :** 標準出力のレベルを指定します。1にすると詳細な情報が出力されます。


``file``\ セクション
================================

``input``\ と\ ``output``\ のサブセクションからなります。
入力ファイルおよび出力ファイルについて、ファイルの種別、格納するディレクトリやファイル名などの情報を指定します。
以下、順に説明します。

``file.input``\ セクション
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

キー\ ``chi0q_init``\ 、\ ``trans_mod``\ 、\ ``green_init``\ 、\ ``sigma_init``\ (FLEXモード)は大文字・小文字を区別しません（\ ``Trans_Mod``\ は\ ``trans_mod``\ として読まれます）。同じキーを綴りを変えて2回指定するとエラーになります。

- ``path_to_input``

  **形式 :** str型 (デフォルトは "" (空文字列))

  **説明 :** 入力ファイルの格納されているディレクトリを指定します。


- ``chi0q_init``

  **形式 :** str型

  **説明 :** 計算済みの既約感受率\ :math:`\chi_0(\vec{q})`\ を利用して感受率を計算する場合に利用します。既約感受率のデータを格納したファイルの名前を指定します。
  ファイルは Numpy zip 形式です。
  ``file.output``\ の\ ``chi0q``\ の出力ファイル形式に対応しています。


- ``trans_mod``

  **形式 :** str型

  **説明 :** UHF法で近似した相互作用項を含む一体項を RPA の初期値として利用します。UHFk の\ ``file.output.rpa``\ に指定した出力ファイルのファイル名を指定します。

  Eliashberg ソルバー\ ``hwave_sc``\ は、同じバンドを\ :math:`\chi_0(\mathbf{q})`\ 、化学ポテンシャル、ペアリング核の Green 関数に用います。スピンに依存しない組み立て後のバンド（エネルギーの単位で絶対許容誤差\ :math:`10^{-10}`\ 。\ ``[eliashberg] spin_free_tol``\ で変更でき、その範囲内のバンドはスピン平均されます。ただしスピン平均は\ ``hwave_sc``\ 自身が\ :math:`\chi_0(\mathbf{q})`\ を計算する場合、すなわち\ ``chi0q_mode = "calc"``\ またはボンド経路に限られ、\ ``chi0q_mode = "load"``\ ではスピン平均は行われません）のみに対応し、スピンに依存するバンドは拒否します（issue #88）。外部の\ ``bond_green``\ を指定した場合、このバンドは Green 関数には使われません。\ ``green_init``\ からバンドを作る場合や\ ``Extern``\ 場を含む場合も同様です。スピン軌道モード（\ :ref:`sc_so_bond_green`\ ）では、このバンドは引き続き、\ ``bond_green``\ のファイルに記録されたバンドとの照合と、相互作用の行とあわせて入力が\ :math:`S_z`\ を保存するかどうかの判定に使われます。Eliashberg チュートリアルの\ ``chi0q_mode``\ の注を参照してください。


- ``green_init``

  **形式 :** str型

  **説明 :** RPA の初期値として与える Green 関数を格納したファイルの名前を指定します。UHFk の\ ``green``\ の出力ファイル形式に対応しています。\ ``trans_mod``\ が指定されている場合、\ ``green_init``\ は使われません。一体バンドは\ ``Transfer``\ のバンドに Green 関数の Hartree-Fock 平均場（すべての相互作用の Hartree 項と Fock 項。UHFk が\ ``flag_fock = true``\ で平均場ハミルトニアンを作るのと同じ方法で組み立てます）を加えたもので、``flag_fock = true``\ （既定値）の UHFk 計算が同じ解に対して出力する\ ``trans_mod``\ のバンドと一致します（\ :ref:`Eliashberg チュートリアルの平均場バンドの注 <sc_mean_field_band_note>`\ を参照）。\ ``flag_fock = false``\ で得た UHFk 解には、その\ ``trans_mod``\ （Hartree 項のみのバンド）を使ってください。\ ``green_init``\ では Fock 項が加わります。元の格子の並進対称性を破る\ ``SubShape``\ の UHFk 状態では、保存された\ ``green``\ も\ ``trans_mod``\ も、読み戻したときに収束したバンドを再現しません（issue #294）。issue #278 より前は Fock 項が含まれていませんでした。

- ``sigma_init``

  **形式 :** str型（FLEXモードのみ）

  **説明 :** FLEX の SCF ループの初期自己エネルギーとして読み込む\ ``sigma.npz``\ （以前の FLEX 計算の出力）のファイル名を指定します。パスは\ ``path_to_input``\ からの相対で解決されます。``CellShape``\ と\ ``Nmat``\ は現在の計算と一致している必要があります（不一致は即エラー）。詳細は FLEX チュートリアルの「SCFループのウォームスタート」を参照してください。\ ``flex_hartree_fock = true``\ の計算では、同じ設定の計算が出力した\ ``sigma.npz``\ （``sigma_convention = "split"``\ 、\ ``sigma_static``\ と\ ``sigma_fluct``\ を含む）のみが受理され、2つの成分は保存されたままの形でループの初期値になります（\ ``flex_sigma_hermitian_projection``\ の射影を除く）。同時に平均場（``trans_mod`` / ``green_init``\ ）を指定すると拒否されます。旧形式または\ ``"total"``\ 形式のアーカイブは\ ``hwave_sigma_split``\ で変換してください（:ref:`flex_bond_hf`\ を参照）。

  読み込み時に、種の\ :math:`\Sigma(\mathbf{k}, i\omega_n) = \Sigma(\mathbf{k}, -i\omega_n)^\dagger`\ からの
  相対偏差を測り、次の二つの場合を区別します。(1) 偏差が\ :math:`10^{-3}`\ を超えると、
  ``flex_sigma_hermitian_projection``\ が有効（種を射影し、除去した偏差をログに出す）でも
  無効（種をそのまま使う）でも警告します。(2) 射影なしでそのまま使われる、非因果的で強く
  非対称なアーカイブは、\ ``flex_hartree_fock = true``\ では等時刻密度のエルミート性の
  検査に失敗します。\ ``flex_guard_policy = "refuse"``\ では\ ``flex_hf_density_tol``\ で拒否され、
  ``"warn"``\ では警告になります。事前に\ ``hwave_sigma_split --check``\ で確認できます。


``file.input.interaction``\ セクション
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

乱雑位相近似で、幾何情報や相互作用のタイプと定義ファイルとの対応付けを行います。
このセクションのキーは大文字・小文字を区別しません（\ ``geometry``\ は\ ``Geometry``\ として扱います）。同じキーを大文字・小文字を変えて複数回指定するとエラーになります。

- ``path_to_input``

  **形式 :** str型

  **説明 :** 入力ファイルを格納するディレクトリを指定します。\ ``file.input``\ セクションの\ ``path_to_input``\ とは独立に指定できます。

- ``Geometry``

  **形式 :** str型

  **説明 :** 幾何情報のファイル名を指定します。

- ``Transfer``, ``CoulombIntra``, ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``, ``PairLift``, ``PairHop``, ``Extern``

  **形式 :** str型

  **説明 :** 各相互作用の係数ファイル名を指定します。
  二体相互作用項 (``CoulombIntra``, ``CoulombInter``, ``Hund``, ``Ising``, ``Exchange``, ``PairLift``, ``PairHop``) の指定がない場合は、``chi0q``\ のみを計算して終了します。


``file.output``\ セクション
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``path_to_output``

  **形式 :** str型 (デフォルトは "output" )

  **説明 :** 出力ファイルを格納するディレクトリを指定します。

- ``chi0q``

  **形式 :** str型

  **説明 :** 既約感受率行列\ :math:`\chi_0(\vec{q})`\ を出力するファイル名を指定します。このキーワードがない場合には情報は出力されません。

- ``chiq``

  **形式 :** str型

  **説明 :** 感受率行列\ :math:`\chi(\vec{q})`\ を出力するファイル名を指定します。このキーワードがない場合には情報は出力されません。

- ``longitudinal_bond``

  **形式 :** str型 (デフォルトは\ ``longitudinal_bond.npz``\ 。FLEXモードのみ)

  **説明 :** ボンド分解した動的感受率の専用アーカイブのファイル名です。FLEX モードで\ ``longitudinal_bond_channels = true``\ かつ\ ``longitudinal_bond_output_full = true``\ の場合にのみ書き出されます（:ref:`flex_bond_hf`\ を参照）。\ ``.npz``\ 拡張子のない名前には他の\ ``.npz``\ 出力と同様に拡張子が付加されます。他の出力ファイルと同じファイルに解決される指定は、計算開始前に拒否されます。\ ``enable_spin_orbital = true``\ ではスピン軌道ボンドアーカイブ（\ :ref:`flex_so_bond_archive`\ ）の名前です。このとき\ ``longitudinal_bond_output_full = true``\ では\ ``[file.output] green``\ が必要で（アーカイブはそのファイルを対となるファイルとして記録します）、\ ``green``\ ファイルは同じディレクトリかその下に置く必要があり、\ ``longitudinal_bond_output_full = true``\ がなければこのキーは INFO 付きで無視されます。

- ``eliashberg_bond_singlet``\ 、\ ``eliashberg_bond_triplet``\ 、
  ``eigenvalue_bond_singlet``\ 、\ ``eigenvalue_bond_triplet``\ 、
  ``gap_bond_singlet``\ 、\ ``gap_bond_triplet``

  **形式 :** str型 (デフォルトはそれぞれ\ ``eliashberg_bond_singlet.npz``\ ・
  ``eliashberg_bond_triplet.npz``\ ・\ ``eigenvalue_bond_singlet.dat``\ ・
  ``eigenvalue_bond_triplet.dat``\ ・\ ``gap_bond_singlet.dat``\ ・
  ``gap_bond_triplet.dat``\ 。FLEXモードのみ)

  **説明 :**
  インプロセスのボンド分解対形成ステップ（``[mode.param]
  longitudinal_bond_pairing``\ 。前述の\ ``mode.param``\ セクションを
  参照）の出力ファイル名です。リクエストしたチャネルごとに、
  周波数分解したギャップのアーカイブ・先頭固有値のファイル・
  単一周波数でのギャップのスライスを指定します
  （:ref:`出力リファレンス <subsec:eliashberg_bond_outputs>`\ を参照）。
  ``.npz``\ 拡張子のないアーカイブ名には他の\ ``.npz``\ 出力と同様に
  拡張子が付加されます。他の出力ファイルと同じファイルに解決される
  指定は、計算開始前に拒否されます。

- ``scf_status``

  **形式 :** str型 (デフォルトは\ ``"scf_status.dat"``\ 。FLEXモードのみで、RPAは出力しません)

  **説明 :**
  SCFループの収束状態 (\ :ref:`subsec:scf_status_flex.dat`\ ) を出力するファイル名を指定します。
  デフォルトで出力され、収束しなかった場合にも出力されます。空文字列\ ``""``\ を指定した場合には出力されません。
  値は文字列でなければならず、その計算の他の結果ファイル (\ ``.npz``\ の付加やデフォルトの名前を含め、大文字・小文字を区別せずに比較した、実際に書かれるファイル) と同じファイルにはできません。
  他の出力がステータスファイルと同じ名前になっている入力 (例えば\ ``energy = "scf_status.dat"``\ ) は、計算開始前にエラーとなります。\ ``scf_status``\ を別の名前にするか\ ``""``\ にしてください。
  キー名は完全一致で照合されます。
