.. highlight:: none

.. _subsec:scf_status_flex.dat:

scf_status (FLEX)
~~~~~~~~~~~~~~~~~

FLEX計算の自己無撞着(SCF)ループの収束状態 (収束したか、最後の残差、収束判定値、ステップ数) を出力します。
UHF系ソルバーが出力するものと同じファイル・同じ形式 (バージョン1) です (\ :ref:`subsec:scf_status_uhfk.dat` を参照)。
ただし、最終的な自己エネルギーが因果的かどうかを示す行\ ``sigma_max_im_eigenvalue``\ が1行加わります。
このファイルはデフォルトで出力ディレクトリに\ ``scf_status.dat``\ として、その計算の他のすべての結果ファイルの後に出力され、収束しなかった場合にも出力されます。
したがって、出力の途中で失敗した場合 (ディスクが一杯になった場合など) は、新しいステータスファイルは出力されません。
ファイル名は\ ``file.output``\ セクションのキーワード\ ``scf_status``\ で指定でき、\ ``scf_status = ""``\ とすると出力されません。
RPAソルバーは自己無撞着ではないため、このファイルを出力しません。

以下にファイル例を記載します (FLEXのチュートリアル\ ``docs/tutorial/Hubbard/FLEX/1orb``\ 。\ ``residual``\ と\ ``sigma_max_im_eigenvalue``\ の末尾の桁はプラットフォームやNumPyのバージョンによって異なることがあります)。

::

    format_version = 1
    solver = FLEX
    converged = true
    residual = 9.241239264910247e-07
    eps = 1e-06
    iterations = 64
    iteration_max = 100
    residual_definition = relative_frobenius:flex_sigma
    note =
    sigma_max_im_eigenvalue = -0.05508510078822832

ファイル形式
^^^^^^^^^^^^

各行はちょうど\ ``key = value``\ と改行からなり、\ ``=``\ の両側に空白を1つずつ置き、それ以外の空白は入りません。
キーは常に以下の順に並びます。値が空のときは\ ``key =``\ の後に空白1つと改行だけが続きます (通常の計算の\ ``note =``\ など)。

-  ``format_version = 1``

-  ``solver = FLEX``

-  ``converged = [converged]``

-  ``residual = [residual]``

-  ``eps = [eps]``

-  ``iterations = [iterations]``

-  ``iteration_max = [iteration_max]``

-  ``residual_definition = [residual_definition]``

-  ``note = [note]``

-  ``sigma_max_im_eigenvalue = [sigma_max_im_eigenvalue]`` (SCFステップを1回も行わなかった場合と、この行を出力しない以前のバージョンのファイルにはありません)

パラメータ
^^^^^^^^^^

-  ``[converged]``

   **形式 :** ``true``\ または\ ``false``

   **説明 :**
   収束してループが終了した場合に\ ``true``\ となります。判定基準は計算の種類によって異なります (\ ``[residual_definition]``\ を参照)。

-  ``[residual]``

   **形式 :** float型 (Pythonの\ ``repr``\ による全桁表示) または\ ``nan``

   **説明 :**
   最後に完了したステップの (混合前の) 残差です。定義は計算の種類によって異なります (後述)。
   ステップを1回も行わなかった場合、または最後のステップの残差が有限でなかった場合 (\ ``[note]``\ を参照) は\ ``nan``\ です。

-  ``[eps]``

   **形式 :** float型

   **説明 :**
   収束判定値 (\ ``mode.param``\ の\ ``EPS``\ )。1より小さいfloat型の\ ``EPS``\ はそのまま判定値となり、それ以外では判定値は\ :math:`10^{-\mathrm{EPS}}`\ です。

-  ``[iterations]``

   **形式 :** int型

   **説明 :** 完了したSCFステップの数 (収束したステップを含む)。

-  ``[iteration_max]``

   **形式 :** int型

   **説明 :** ``mode.param``\ の\ ``IterationMax``\ 。

-  ``[residual_definition]``

   **形式 :** 文字列

   **説明 :**
   ``[residual]``\ がどの残差であるか、したがって収束の判定規則を表します。計算の種類に応じて、下記の2つのいずれかです。

-  ``[note]``

   **形式 :** 文字列 (空の場合あり)

   **説明 :**
   通常の計算では空です。それ以外では次のいずれかです。

   - ``no SCF step performed``\ : ``IterationMax = 0``\ の場合 (後述)。
   - ``residual not finite after step <n>``\ : 最後に完了したステップ\ ``<n>``\ の残差がNaNまたは無限大だった場合。このとき\ ``residual``\ は\ ``nan``\ 、\ ``converged``\ は\ ``false``\ です。

-  ``[sigma_max_im_eigenvalue]``

   **形式 :** float型 (Pythonの\ ``repr``\ による全桁表示) または\ ``nan``

   **説明 :**
   最終的な自己エネルギーについての\ :math:`[\Sigma(\mathbf{k}, i\omega_n) - \Sigma(\mathbf{k}, i\omega_n)^\dagger]/2i`\ の固有値の、スピンブロック、\ :math:`\mathbf{k}`\ 、正の松原振動数にわたる最大値です。単位は入力のエネルギーの単位です。
   評価できなかった場合は\ ``nan``\ です。\ :ref:`flex_causality`\ を参照してください。

残差と収束の判定規則
^^^^^^^^^^^^^^^^^^^^

**通常の計算** (\ ``flex_hartree_fock``\ も\ ``longitudinal_bond_channels``\ も使わない場合): \ ``residual_definition = relative_frobenius:flex_sigma``\ 。残差は

.. math::

   R = \frac{\lVert \Sigma_{\rm new} - \Sigma_{\rm old} \rVert_F}
            {\lVert \Sigma_{\rm new} \rVert_F}

で、自己エネルギーの配列全体について計算します (\ :math:`\lVert \Sigma_{\rm new} \rVert_F < 10^{-30}`\ のときは分母で割らず、差のノルムそのものを用います)。
ステップの後に\ :math:`R < \mathrm{eps}`\ となれば収束です。1ステップで十分です。

**flex_hartree_fock または longitudinal_bond_channels を使う計算**: \ ``residual_definition = flex_max_sigma_green_component``\ 。
各ステップで (いずれも混合前に) 3つの残差を計算します。自己エネルギー\ :math:`\Sigma`\ の相対変化 (上と同じ量)、グリーン関数\ :math:`G`\ の相対変化、分割した自己エネルギーの2つの成分 (静的部分と揺らぎ部分) の相対変化です。
ファイルの\ ``residual``\ はこの3つのうち最大のもので、いずれかが有限でない場合は\ ``nan``\ です。
3つの残差がすべて\ ``eps``\ 未満となるステップが\ **3回連続**\ したときに初めて収束となります。
ステータスファイルに記録されるのは結果 (\ ``converged``\ ) であってこの回数ではないため、\ ``IterationMax``\ で停止した計算が\ ``residual < eps``\ でも\ ``converged = false``\ となることがあります。これは正しい出力であり、ファイルの不整合ではありません。

**flex_stoner_cap を指定した計算**: どちらの種類の計算でも、相互作用を弱めたステップは収束とみなしません。
弱めたまま自己エネルギーが変化しなくなった計算はそこで停止し、\ ``residual < eps``\ でも\ ``converged = false``\ となります。\ ``iterations``\ は通常\ ``iteration_max``\ より小さく、\ ``note``\ は空のままです。理由はログの WARNING に出力されます。
この計算の結果は使わないでください（\ ``sigma``\ と\ ``green``\ は弱めた相互作用に対するもので、感受率は RPA の極を超えています）。判定には\ ``residual``\ ではなく\ ``converged``\ を使ってください。対処は\ :ref:`Ch:Config_rpa`\ の\ ``flex_stoner_cap``\ を参照してください。

IR 基底（\ ``matsubara_basis = "ir"``\ ）では3つの残差を\ ``Nmat``\ 個の一様な振動数ではなくスパースな IR ノード（各ノードは等しい重み）の上で測るため、同じ\ ``eps``\ でも一様グリッドとは基準が異なります。

.. _flex_causality:

最終的な自己エネルギーの因果性
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

物理的な解の自己エネルギーは因果的です。すなわち、\ :math:`\omega_n > 0`\ で\ :math:`[\Sigma(\mathbf{k}, i\omega_n) - \Sigma(\mathbf{k}, i\omega_n)^\dagger]/2i`\ は正の固有値を持ちません。
FLEXの方程式にはこの条件を破る自己無撞着解もあり、ループがそのような解に収束することがあります。\ ``converged``\ や\ ``residual``\ からは分かりません。
そのため、SCFステップを1回以上行った計算は、収束したかどうかによらず、この固有値の最大値を\ ``sigma_max_im_eigenvalue``\ として出力します。

-  **負またはゼロ**: 因果的です。最大値は多くの場合、自己エネルギーが小さくなる振動数グリッドの上端付近で決まるため、正しい計算でもゼロに近いことがよくあります。この値は解の良し悪しの尺度ではありません。

-  **正 (丸め誤差を超える場合)**: 解は因果的でなく、したがって物理的ではありません。値が正の振動数での\ :math:`|\Sigma|`\ (\ ``flex_hartree_fock``\ を使う計算ではその振動数依存部分) の最大値の\ :math:`10^{-8}`\ 倍を超えると、WARNINGを1回出力します (それより小さい正の値は丸め誤差です)。
   結果は変更されず、すべてのファイルが出力されますが、それらは使うべきではありません。収束前に停止した計算では、その後の反復で抜け出す過渡的な状態であることもあります。

-  ``nan``: 値を評価できなかったか、自己エネルギーが有限ではありません。WARNINGを出力します。

因果的な解を得るには、より高い温度での因果的な解を初期自己エネルギー (\ ``sigma_init``\ ) として、温度を段階的に下げながら計算し、各段階でこの値を確認してください。
``mixing_scheme = "anderson"``\ を使っていた場合は、\ ``"linear"``\ にすると非因果的な解を避けられることがありますが、保証はありません。強結合・低温で\ :math:`\Sigma = 0`\ から始めると、線形混合でも非因果的な解に至ることがあります。
このような始め方でどの解に至るかは\ ``Mix``\ に対して不規則に変わり、\ ``Mix``\ を小さくすれば安全というわけではありません。
松原振動数が少ない場合、\ ``0.0``\ (デフォルト) と\ ``1.0``\ 以外の\ ``coeff_tail``\ は解そのものを非因果的にすることがあります。その場合はこの2つの値のどちらかにしてください。

最初の数反復が RPA の極を超えている場合 (ログの Stoner 因子が 1 以上) は、\ ``flex_stoner_cap = 0.98``\ を指定すると極の下に保たれ、多くの場合そのまま因果的な解に至ります。ただし、これも保証ではありません。

IR基底では、この値は\ ``sigma.npz``\ の一様グリッドではなく、自己エネルギーを計算するサンプリングノードの上で評価します。
自己エネルギーの静的 (Hartree-Fock) 部分はエルミートなので寄与しません。

不変条件
^^^^^^^^

-  ``eps``\ は有限の正の値です。

-  :math:`0 \le`\ ``iterations``\ :math:`\le`\ ``iteration_max``\ です。

-  ``iterations``\ > 0 のとき、\ ``residual``\ は有限の非負の値か、または注記\ ``residual not finite after step <n>``\ を伴う\ ``nan``\ です。

-  ``converged = true``\ のとき、\ ``iterations``\ > 0 かつ\ ``residual``\ < ``eps``\ です。\ ``flex_hartree_fock``\ または\ ``longitudinal_bond_channels``\ を使う計算では、逆は成り立ちません (3回連続が必要なため)。\ ``flex_stoner_cap``\ を指定した計算でも、逆は成り立ちません。

-  ``iterations = 0``\ のとき、\ ``converged = false``\ かつ\ ``residual = nan``\ であり、\ ``sigma_max_im_eigenvalue``\ の行はありません。それ以外でこの行がある場合、値は有限か\ ``nan``\ で、無限大にはなりません。

SCFステップを行わない場合
^^^^^^^^^^^^^^^^^^^^^^^^^^

``IterationMax = 0``\ の場合は、ステータスファイルが出力されます (\ ``iterations = 0``\ 、\ ``converged = false``\ 、\ ``residual = nan``\ 、注記\ ``no SCF step performed``\ )。
それ以外に何が出力されるかは計算の種類によります。

-  通常の計算では\ ``scf_status.dat``\ **のみ**\ が出力されます。\ ``energy``\ 、\ ``green``\ 、\ ``sigma``\ 、感受率などの他の出力は行われません。
   ``scf_status = ""``\ の場合は何も出力されません。以前のバージョンでは、この場合\ ``KeyError: 'chi0q'``\ で停止していました (issue #381の一部)。

-  ``flex_hartree_fock``\ または\ ``longitudinal_bond_channels``\ を使う計算では、従来どおり開始状態の\ ``energy``\ 、\ ``green``\ 、\ ``sigma``\ も出力されます。
   最後の写像の出力 (\ ``chi0q``\ 、\ ``chiq_s``\ 、\ ``chiq_c``\ 、\ ``chiq``\ とボンドアーカイブ) は、それを作るステップがないため出力されません。

すべてのFLEX計算で、\ ``IterationMax``\ は0以上の整数でなければなりません。負の数、浮動小数点数 (\ ``0.5``\ のほか\ ``100.0``\ や\ ``1e3``\ も含む)、文字列 (\ ``"0"``\ )、真偽値を指定すると、計算を始める前にエラーで停止し、何も出力されません。
以前のバージョンでは、\ ``flex_hartree_fock``\ または\ ``longitudinal_bond_channels``\ を使う計算でのみこれを確認し、通常の計算では値を整数に変換していました (issue #381)。
``hwave.results.read_scf_status``\ は、このような値を含む入力を拒否します。パッケージの他のFLEX用リーダーは、ステータスファイルがなければ拒否し、あれば警告を出してファイルを読み込みます。
以前の計算の出力を読むには、入力ファイルの\ ``IterationMax``\ を整数に書き換えてください。
このような値を使った\ ``hwave_tsweep``\ の途中の計算は再開できません。新しい\ ``output_dir``\ で最初からやり直してください。

計算が失敗した後に残る古いファイル
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

エラーで終了した計算 (例えば化学ポテンシャルの探索の失敗や、\ ``flex_hartree_fock``\ を使う計算での有限でない値) は結果ファイルを出力せず、削除もしません。
したがって、同じ出力ディレクトリにある以前の計算のステータスファイルは\ **残ります**\ 。
別の計算のファイルをこの計算の結果として読んでしまわないよう、パラメータ点ごとに出力ディレクトリ (\ ``path_to_output``\ ) を分けてください。

``hwave.results.read_scf_status``\ は典型的な不一致を検出しますが、すべてではありません。

-  ``solver``\ または\ ``residual_definition``\ が入力と一致しないステータスファイルは拒否します。また\ ``read_scf_status``\ 自身は、\ ``eps``\ または\ ``iteration_max``\ が入力と異なるものも拒否します。パッケージの他のFLEX用リーダーは、\ ``EPS``\ または\ ``IterationMax``\ が異なる場合に警告を出すだけで、ファイルを読み込みます。

-  ``flex_hartree_fock``\ または\ ``longitudinal_bond_channels``\ を使う計算では、ファイルを、存在するすべてのアーカイブ (\ ``green``\ 、\ ``sigma``\ 、感受率、ボンドアーカイブ) に保存された収束の記録とも照合し、いずれかが食い違う場合は別の計算のファイルとして拒否します。

-  ``T``\ 、\ ``U``\ 、フィリングの変更は検出\ **しません**\ 。通常の計算には照合できるアーカイブの記録がありません。

ソルバーは受け付けるが、リーダーが比較できる判定値を与えない\ ``EPS``\ の値があります (0以下のfloat型の\ ``EPS``\ 、\ ``"6"``\ のような文字列、真偽値)。
そのような計算でもステータスファイルは出力されますが、\ ``read_scf_status``\ はそれを拒否します。他のFLEX用リーダーは警告を出し、その計算のファイルを読み込みます。

ファイルの読み込み
^^^^^^^^^^^^^^^^^^

``hwave.results.read_scf_status``\ は因果性の値を\ ``meta["sigma_max_im_eigenvalue"]``\ として返します。この行のないファイルも従来どおり読み込まれ、その場合このキーはありません。

``hwave.results.read_scf_status``\ は、FLEXの計算ではステータスファイルを情報源とします (\ ``source_kind = "scf_status"``\ )。
FLEXがこのファイルを出力するようになる前の出力や\ ``scf_status = ""``\ の計算は従来どおり読み込まれます。\ ``flex_hartree_fock``\ または\ ``longitudinal_bond_channels``\ を使う計算ではアーカイブの収束の記録から、それ以外の計算は\ ``unknown``\ となります (収束の情報は実行ログにのみあります)。

.. note::

   キー名\ ``scf_status``\ は、\ ``file.output``\ の他のキーと同様に完全一致で照合されます (\ ``SCF_Status``\ は別のキーとして扱われます)。
   値は文字列でなければならず、またステータスファイルはその計算の他の結果ファイルと同じファイルであってはなりません。
   ファイルは実際に書かれる形で比較されます。すなわち、パスとシンボリックリンクを解決し、どのプラットフォームでも大文字・小文字を区別せず (\ ``Energy.dat``\ は\ ``energy.dat``\ と同じ)、NumPyが付ける\ ``.npz``\ とデフォルトの名前 (\ ``chiq_s``\ 、\ ``chiq_c``\ 、\ ``longitudinal_bond``\ とペアリングの出力) を含めて比較します。
   この確認には、その設定では実際には出力されないものも含め、ソルバーが書きうるすべてのファイル名が使われます。
   他の出力がステータスファイルと同じ名前になっている入力 (例えば\ ``energy = "scf_status.dat"``\ ) は、計算開始前にエラーとなります。\ ``scf_status``\ を別の名前にするか\ ``""``\ にしてください。
   UHFの計算とFLEXの計算が同じ\ ``path_to_output``\ を使うと、互いのステータスファイルを上書きします。リーダーは不一致を拒否します (\ ``solver 'FLEX', but the input is a UHFk run``\ )。計算ごとに出力ディレクトリを分けてください。
