.. highlight:: none

相互作用指定ファイル
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

次の形で表わされるハミルトニアンの一体項および二体相互作用項について、その係数\ :math:`T_{\alpha\beta}(r_{ij})`\ および\ :math:`J_{\alpha\beta}(r_{ij})`, :math:`V_{\alpha\beta}(r_{ij})`, :math:`U_{\alpha}`\ を共通のWannier90(-like)形式で記述します。
なお、乱雑位相近似では一般化二体相互作用 InterAll 形式には対応していません。

    
    **Transfer**:
      :math:`\sum_{ij\alpha\beta\sigma} T_{\alpha\beta}(r_{ij})\,c_{i\alpha\sigma}^{\dagger}c_{j\beta\sigma}^{\phantom{\dagger}}`
    **Extern**:
      :math:`\sum_{ij\alpha\beta\sigma_1\sigma_2} H_{\alpha\beta}(r_{ij})\,\sigma^z_{\sigma_1\sigma_2}\,c_{i\alpha\sigma_1}^{\dagger}c_{j\beta\sigma_2}^{\phantom{\dagger}}`, :math:`\quad\sigma^z=\text{diag}(1,-1)`
    **CoulombIntra**:
      :math:`\sum_{i\alpha} U_\alpha\,n_ {i\alpha\uparrow} n_{i\alpha\downarrow}`, :math:`\quad n_{i\alpha\sigma}=c_{i\alpha\sigma}^{\dagger}c_{i\alpha\sigma}^{\phantom{\dagger}}`
    **CoulombInter**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} V_{\alpha\beta}(r_{ij})\,n_{i\alpha} n_{j\beta}`, :math:`\quad n_{i\alpha}=n_{i\alpha\uparrow}+n_{i\alpha\downarrow}`
    **Coulomb**:
      CoulombIntra と CoulombInter をまとめた形式（RESPACK の\ ``zvo_ur.dat``\ を想定）。:math:`r=0`\ かつ同一軌道（:math:`\alpha=\beta`\ ）の成分を CoulombIntra、それ以外を CoulombInter として読み込みます。CoulombIntra/CoulombInter を個別に指定するのと等価です。
    **Hund**:
      :math:`-\frac{1}{2}\sum_{ij\alpha\beta} J_{\alpha\beta}^{\rm Hund}(r_{ij}) \left( n_{i\alpha\uparrow} n_{j\beta\uparrow} + n_{i\alpha\downarrow} n_{j\beta\downarrow} \right)`
    **Ising**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} J_{\alpha\beta}^{\rm Ising}(r_{ij}) (n_{i\alpha\uparrow} - n_{i\alpha\downarrow})(n_{j\beta\uparrow} - n_{j\beta\downarrow})`
    **PairHop**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} \left[ J_{\alpha\beta}^{\rm PH}(r_{ij})\,c_{i\alpha\uparrow}^{\dagger} c_{j\beta\uparrow}^{\phantom{\dagger}} c_{i\alpha\downarrow}^{\dagger} c_{j\beta\downarrow}^{\phantom{\dagger}} + h.c. \right]`
    **Exchange**:
      :math:`\sum_{ij\alpha\beta} J_{\alpha\beta}^{\rm Ex}(r_{ij})\,c_{i\alpha\uparrow}^\dagger c_{j\beta\uparrow}^{\phantom{\dagger}} c_{j\beta\downarrow}^\dagger c_{i\alpha\downarrow}^{\phantom{\dagger}}`
    **PairLift**:
      :math:`\frac{1}{2}\sum_{ij\alpha\beta} \left[ J_{\alpha\beta}^{\rm PairLift}(r_{ij})\,c_{i\alpha\uparrow}^{\dagger} c_{i\alpha\downarrow}^{\phantom{\dagger}} c_{j\beta\uparrow}^{\dagger} c_{j\beta\downarrow}^{\phantom{\dagger}} + h.c. \right]`

.. note::

   上の式のいくつかは、ソルバーが以前から実装している内容に合わせて修正した
   ものです。\ **入力ファイルを変更する必要はなく**\ 、数値結果も変わりません。

   - **因子 1/2**\ （CoulombInter, Hund, Ising, PairHop, PairLift）: 和はすべての
     順序対、すなわち宣言したすべての行についてとります。値 :math:`X`\ の各行
     :math:`(R, \alpha, \beta)`\ には値 :math:`X^{*}`\ の相方の行
     :math:`(-R, \beta, \alpha)`\ が必要で（下記参照）、両者は同じボンドを
     表します。これらの型では相方の行が元の行と同じ項（PairHop と PairLift では
     エルミート共役まで含めた同じ括弧）を与えるため、各行はその半分を担います。
     値 :math:`V`\ の CoulombInter の行の組で宣言したボンドは
     :math:`V n_{i\alpha} n_{j\beta}`\ を1回だけ与えます。これは各ボンドの
     両方向を列挙する RESPACK の\ ``zvo_ur.dat``\ の規約です。改訂前の本ページ
     ではこの因子が抜けていました。\ **Exchange**\ には因子は不要です。その
     被加数には明示的な\ ``h.c.``\ がなく、相方の行がその行の項のエルミート
     共役を与えるため、記載どおりの和がボンドの項を1回だけ与えます。

   - **Hund**: 実装されている規約は上のとおりマイナス符号を伴います。
     したがって強磁性的な（同スピン間で引力的な）Hund 結合は、係数
     :math:`J^{\rm Hund}_{\alpha\beta}(r_{ij})`\ を正の値として宣言します。
   - **PairLift**: 宣言した各行はそのエルミート共役とともにハミルトニアンに
     含まれます（``PairHop``\ と同様）。改訂前の本ページでは\ ``+ h.c.``\ の
     記載が漏れていました。

.. _rpa_interaction_orientation:

.. note::

   **規約：**\ 上の全ての式で\ :math:`r_{ij} = R_j - R_i`\ です。すなわち
   ``[rx] [ry] [rz] [alpha] [beta] ...``\ という行は、軌道\ ``[alpha]``\ を
   元のセルに、軌道\ ``[beta]``\ を\ :math:`\vec{r} = (r_x, r_y, r_z)`\ だけ
   並進したセルに置きます。これは一体項のファイルでも二体項のファイルでも
   同じです。

   **ボンドの配置の修正（issue #232）：**\ 同じ\ ``(R, a, b)``\ をもつ二体項の行と
   一体項の行は、Wannier90 の\ ``hr.dat``\ や RESPACK の\ ``zvo_*r.dat``\ の形式が
   定義するとおり、同じボンドに作用します。以前のバージョンでは、これが全ての
   箇所で守られていませんでした。RPA ソルバー（v1.0.1 までのリリース版を
   含みます）、FLEX の頂点（``flex_second_order = "local"``\ とボンド分解
   チャネルを含みます）、および Eliashberg の頂点は、オフサイトの二体行を
   対応する一体項の行とは\ **逆向きの**\ ボンドに置いていました。リリース版の
   ``UHFk``\ は正しく置いていました（issue #193 から #232 までの間の開発版は
   リリースには含まれていませんが、そこでは\ ``UHFk``\ と\ ``FLEX``\ の
   Hartree-Fock 項もあわせて逆向きのボンドに移されていました）。issue #232 を
   含む最初のリリースからは、全てのソルバーが上の規約に従います。結果が変わるのは、
   :math:`R \to -R`\ について対称でない
   （\ :math:`X_{ab}(R) \neq X_{ab}(-R)`\ ）オフサイト行がある場合だけで、
   これは多軌道の RESPACK 入力では一般的な場合です。異なる2つの軌道
   :math:`a \neq b`\ の間のボンドは、\ :math:`X_{ab}(R)`\ とその相手
   :math:`X_{ba}(-R)`\ の組として宣言され、\ :math:`X_{ab}(-R)`\ （同じ軌道の組の、
   鏡映したボンド上の値）は一般には異なる値です。全てのオンサイト相互作用、
   全ての実数の単一軌道入力、および\ :math:`X_{ab}(R) = X_{ab}(-R)`\ を満たす
   全てのテーブルは影響を受けません（複素数のオフサイト\ ``PairHop``\ は、
   :math:`-R`\ での係数が複素共役になるため、単一軌道でも影響を受けます）。\ **入力ファイルを変更する必要はありません。**

   **以前の結果の再現：**\ 以前の RPA、FLEX の頂点、または Eliashberg の結果は、
   全てのオフサイト二体行の変位を反転することで再現できます
   （``[rx] [ry] [rz]`` → ``[-rx] [-ry] [-rz]``\ 。``Transfer``\ などの一体項の行、
   およびオンサイトの行は対象外です。また、軌道の添字を入れ替えてはいけません。
   複素結合に対して誤りになります）。このように変位を反転したファイルが、
   それらのバージョンが実際に解いていたハミルトニアンを表します。例外はボンド分解した
   対形成カーネル（``longitudinal_bond_pairing``\ および\ ``hwave_sc``\ の動的
   ボンド経路）です。このカーネルは軌道が複数ある場合、ギャップを誤った対の幾何で
   ボンドチャネルに結合させてもいたため、これも同時に修正されました。そのため、
   このカーネルの多軌道の結果は、\ :math:`R \to -R`\ について対称なオフサイト
   テーブルであっても変わることがあり、変更したファイルから再現することはできません。
   リリース版の\ ``UHFk``\ の結果は変わりません。\ ``flex_hartree_fock = true``\ を指定した以前の
   ``FLEX``\ 計算は、平均場項と頂点を異なるボンドで評価していたため、単一の
   ファイルでは再現できません。このような再現計算は別のディレクトリで行って
   ください。その出力には、古いハミルトニアンを表すにもかかわらず現在の
   バージョン刻印が記録されます。FLEX の感受率・自己エネルギー・グリーン関数の
   ファイルには現在\ ``sc_vertex_version = 3``\ が、動的ボンドアーカイブには
   ``bond_archive_schema = 3``\ が記録されます。相互作用が\ :math:`R \to -R`\ に
   ついて対称でないオフサイト行を宣言している場合、Eliashberg の各ソルバーおよび
   FLEX の\ ``sigma_init``\ の種はそれより古いファイルを拒否するので、FLEX を再実行してそれらのファイルを再生成してください。以前の配置に
   対する回避策を入れていた場合は取り除き、影響を受ける自己無撞着計算は以前の
   初期値からではなく最初からやり直してください。


以下にファイル例を示します。

::

   wannier90 format for vmcdry.out or HPhi -sdry
       10
      245
    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1
    1    1    1    1    1    1    1    1    1    1    1    1    1    1    1
   ...(略)
    1    1    1    1    1
   -3   -3   -2    1    1  -0.0000269645  -0.0000000000
   -3   -3   -2    1    2  -0.0000071722  -0.0000018600
   -3   -3   -2    1    3  -0.0000083990   0.0000010972
   -3   -3   -2    1    4  -0.0000000990   0.0000000427
   -3   -3   -2    1    5  -0.0000018628  -0.0000003609
   -3   -3   -2    1    6  -0.0000129504  -0.0000014047
   -3   -3   -2    1    7  -0.0000189169   0.0000024697
   -3   -3   -2    1    8   0.0000238115   0.0000014316
   -3   -3   -2    1    9   0.0000036708  -0.0000003266
   -3   -3   -2    1   10   0.0000361752   0.0000003247
   -3   -3   -2    2    1  -0.0000071722   0.0000018600
   -3   -3   -2    2    2   0.0000105028  -0.0000000000
   ...(略)


ファイル形式
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  1行: ヘッダ。任意の文字列を書けます。ただし、Transfer ファイルではトークン\ ``w90spin/1``\ が
   後述のスピン列つき拡張形式（9 列）を選ぶ指定になります。

-  2行: ``[Norbit]``

-  3行: ``[Npts]``

-  4 - :math:`\lceil N_\text{pts} / 15 \rceil + 3`\ 行:
   ``[n_1] [n_2] ...``

-  :math:`\lceil N_\text{pts} / 15 \rceil + 4`\ 行以降:
   ``[r_x] [r_y] [r_z] [alpha] [beta] [J.real] [J.imag]``

パラメータ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

-  ``[Norbit]``

   **形式 :** int型

   **説明 :**
   ユニットセル内の軌道の数\ :math:`N_\text{orbit}`\ を指定します。

-  ``[Npts]``

   **形式 :** int型

   **説明 :**
   並進ベクトル全体が入る直方体に含まれるセルの数を指定します。

-  ``[n1]``, ``[n2]``, ...

   **形式 :** int型

   **説明 :**
   各セルの縮重度を指定します(通常は 1)。一行あたり15点を列挙します。
   Wannier90 の規約と同様に、各セルの係数はその縮重度で割られます。\ *i*\ 番目の値は、
   ファイルに現れる順で\ *i*\ 番目の異なる並進ベクトルに対応します。
   1 以外の値を含む場合は、宣言した個数の並進ベクトルをすべてファイルに書く必要があります。
   9 列形式の\ ``Transfer``\ ファイルでは 1 以外の値は使えません。

-  ``[r_x]``, ``[r_y]``, ``[r_z]``

   **形式 :** int型

   **説明 :**
   並進ベクトルを指定します。
   
-  ``[alpha]``, ``[beta]``

   **形式 :** int型

   **説明 :**
   軌道のインデックスを指定します。
   ``[alpha]``\ が元のセル内の軌道、``[beta]``\ が\ :math:`\vec{r}`\ 離れたセル内の軌道を指します。

-  ``[J.real]``, ``[J.imag]``

   **形式 :** float型

   **説明 :**
   係数\ :math:`J_{\alpha\beta}(\vec{r})`\ の実部と虚部を指定します。


使用ルール
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

本ファイルを使用するにあたってのルールは以下の通りです。

-  行数固定で読み込みを行うため、ヘッダの省略はできません。

-  係数の各行はちょうど 7 列（\ ``[r_x] [r_y] [r_z] [alpha] [beta] [J.real] [J.imag]``\ ）です。\ **リリースノート:**\ 以前のリリースでは 8 列目以降のトークン（行末のコメントなど）を無視していましたが、現在はファイル名と行番号を示すエラーになります。余分なトークンを削除してください。

-  係数行列のうち、省略された要素は 0と仮定します。なお、エルミート共役の相手\ :math:`X_{ba}(-R)`\ が省略された宣言済みエントリは読み込み時に拒否されます（バージョン 2.0 以降）。結合の両方向を宣言してください。また、軌道が自分自身と結ぶオンサイトの非ゼロの CoulombInter の行（\ :math:`R = 0`\ 、\ :math:`\alpha = \beta`\ ）も拒否されます。宣言した各行は\ :math:`V n n`\ の半分を担うので、この行は Hubbard 項\ :math:`U = V`\ と1体の準位シフト\ :math:`V/2`\ になります。CoulombIntra に\ :math:`U = V`\ を書き、\ :math:`V/2`\ は Transfer ファイルのその軌道のオンサイトエネルギーに加えてください（化学ポテンシャルに吸収しても構いません）。

-  並進ベクトルは全て\ ``CellShape``\ 内に収まるとします。RPA と FLEX は Transfer・Extern の行についてこれを検査しません。並進が\ ``CellShape``\ のセルの大きさ\ :math:`L_i`\ に達するか超える（\ :math:`r_i \ge L_i`\ または\ :math:`r_i < -L_i`\ ）行は\ ``CellShape``\ を法として扱われ、メッセージなしでその周期像に加算されます。\ **リリースノート:**\ 以前は、このような行で RPA / FLEX の一体項の構築が\ ``IndexError``\ で停止していました。

-  ``mode.enable_spin_orbital``\ が\ ``true``\ の場合、Transfer項の軌道インデックスは
   インターリーブ規約で解釈され、1〜\ :math:`2 N_\text{orbital}`\ の値をとります。
   複合インデックスは\ :math:`2\alpha + s + 1`\ （1始まり）であり、
   :math:`\alpha = 0, \ldots, N_\text{orbital}-1`\ が物理軌道インデックス、
   :math:`s \in \{0, 1\}`\ がスピンインデックスです。
   ``mode.enable_spin_orbital``\ が\ ``false``\ の場合は、インデックスの範囲が
   1〜\ :math:`N_\text{orbital}`\ の行のみ考慮します。
   Extern はどのモードでも物理軌道インデックス（1〜\ :math:`N_\text{orbital}`\ ）で書きます。
   ``mode.enable_spin_orbital = false``\ の場合、無視した Transfer の行は、ファイルごとに
   件数つきで 1 回警告されます（\ **リリースノート:**\ 以前のリリースでは何も出力せずに
   読み飛ばしていました）。

   .. _rpa_so_index_migration:

   .. warning::

      **1.0.x の RPA スピン軌道入力からの移行。** 次の 2 点が変わったため、両方のファイルを
      修正する必要があります。

      (1) ``geom.dat``: ``Norbit``\ はスピン軌道数（= 物理軌道数 × 2）になりました。値を
          2 倍にし、ワニエ中心の行をスピン軌道ごとに 1 行ずつ書いてください。
      (2) Transfer ファイル: 軌道インデックスの並び順が変わりました。1.0.x ではスピンブロック順
          （\ :math:`1, \ldots, N_\text{orbital}`\ がスピン上向き、
          :math:`N_\text{orbital}+1, \ldots, 2N_\text{orbital}`\ がスピン下向き）でした。
          すべての行の 2 つの軌道インデックスを番号付けし直してください。以前のインデックス
          :math:`i`\ は\ :math:`\alpha = (i-1) \bmod N_\text{orbital}`\ 、
          :math:`s = \lfloor (i-1)/N_\text{orbital} \rfloor`\ を表し、新しいインデックスは
          :math:`2\alpha + s + 1`\ です。2 軌道の場合、以前の 1, 2, 3, 4 は 1, 3, 2, 4 に
          なります。1 軌道の場合は変わりません。

      2 軌道以上の入力で\ ``Norbit``\ だけを 2 倍にしたファイルは\ **警告なしに**\ 読み込まれ、
      異なる模型の計算になります。その他の相互作用ファイルは物理軌道インデックスのままです。
      ``chi0q``\ と\ ``chiq``\ の軸の並び順は 1.0.x と同じスピンブロック順です。ただし、
      バーテックスがオンサイトの交換を含むようになったため、\ ``chiq``\ の値は 1.0.x と
      異なることがあります（\ :doc:`../config/index_config`\ の\ ``spinful_vertex_exchange``\ を
      参照）。

-  **有限でない係数。** Transfer または Extern の係数が有限でない値（\ ``nan``\ または\ ``inf``\ ）の場合、ファイルの読み込み時にどのソルバー（RPA、FLEX、\ ``hwave_sc``\ ）でも拒否されます。エラーメッセージにはファイル名・\ :math:`R`\ ・1 始まりの軌道番号・値が示されます。Transfer については UHFk、UHFr、\ ``hwave_sigma_split``\ の\ ``--bare-transfer``\ ファイルでも同じ検査を行います。

-  **Extern の検査（すべてのモード）。** ``mode.enable_spin_orbital``\ の有無にかかわらず、軌道インデックスが 1〜\ :math:`N_\text{orbital}`\ の範囲外の Extern の行、およびヘッダ（2 行目）が\ :math:`N_\text{orbital}`\ と異なる軌道数を宣言している Extern ファイルは拒否されます。メッセージには、ファイル名と、該当するインデックスおよび有効な範囲が示されます。ヘッダの場合は、ヘッダの軌道数と\ :math:`N_\text{orbital}`\ が示されます。さらに Extern のテーブルはエルミートでなければならず、\ :math:`R`\ を\ ``CellShape``\ を法として評価したとき\ :math:`H_{ab}(R) = H_{ba}(-R)^*`\ が、テーブルの絶対値最大の成分の\ :math:`10^{-8}`\ 倍（絶対値の下限は\ :math:`10^{-12}`\ ）の範囲で成り立たない場合は拒否され、ファイル名と最初に該当する\ :math:`(R, a, b)`\ （\ ``CellShape``\ を法とした値）および両方の値が示されます。これらの検査は\ ``coeff_extern``\ の値にかかわらず、ファイルの読み込み時に行われます。Python から、ファイルではなく Extern のテーブル（\ ``source_files``\ を持たないもの）を渡して RPA・FLEX のソルバーを作る場合は、係数・軌道インデックス・エルミート性の検査だけが行われます。照合するヘッダがないため、呼び出し側が想定した軌道数が\ :math:`N_\text{orbital}`\ と異なっていても検出されません。\ **リリースノート:**\ ``mode.enable_spin_orbital``\ を使わない場合、以前のリリースは範囲外の Extern の行を警告つきで捨て、ヘッダの軌道数を\ :math:`N_\text{orbital}`\ と照合していませんでした。また、以前のリリースはどのモードでも Extern テーブルのエルミート性を検査していませんでした。

-  **スピン軌道モードでの複素係数。** ``mode.enable_spin_orbital = true``\ では、
   すべてのソルバー（RPA、FLEX、\ ``hwave_sc``\ ）が、\ ``CoulombInter``\ ・\ ``Hund``\ ・
   ``Ising``\ ・\ ``Exchange``\ ・\ ``PairLift``\ の行の\ ``[J.imag]``\ （\ ``[V.imag]``\ ）が
   ゼロでないものを、計算の前に拒否します。判定は、読み込んだ係数に対する
   :math:`|\mathrm{Im}\,X| > 10^{-10} + 10^{-8}|X|`\ です。H-wave の宣言規約では
   行とその相手\ :math:`(-R, \beta, \alpha)`\ は同じ演算子にかかるため、虚部は
   演算子としての内容をもたず、以前は黙って畳み込まれていました。メッセージは
   ``<type> coefficient at R=... orbitals (a, b) has an imaginary part (...)``\ で、
   虚部を取り除くよう伝えます。\ ``Exchange``\ では相手が Hermite 共役にかかるため、
   虚部は Dzyaloshinskii-Moriya 型の項になります。この拡張は issue #302 で扱っています。
   物理的な複素位相をもつのは\ ``PairHop``\ だけで、虚部があっても受け入れられます。

-  **スピン軌道モードでない場合の複素係数。** ``mode.enable_spin_orbital``\ を使わない場合、
   ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・\ ``PairLift``\ の行と
   ``Coulomb``\ の非対角の行の複素係数は、それから Hartree-Fock ポテンシャルを作る場面では
   上と同じ判定で拒否されます。\ ``green_init``\ ファイルを与えた RPA（そのバンドはその
   Green 関数の T + Hartree + Fock です）と、\ ``flex_hartree_fock = true``\ の FLEX です。
   メッセージは相互作用の種類・該当要素（\ :math:`R`\ と 1 始まりの軌道番号）・ファイル名を
   示します。それ以外では、RPA と FLEX のバーテックスは従来どおりこの係数の実部だけを読みます。
   **リリースノート:**\ 以前のリリースでは、この二つの場面でもこれらの係数をエラーや警告なしに
   受け付けていました。

-  **スピン列つき拡張形式（9 列）の Transfer。** 1 行目に\ ``w90spin/1``\ を含み、各行が
   ``Rx Ry Rz a b s t Re Im``\ （\ ``a``, ``b``\ は 1 始まりの物理軌道、\ ``s``, ``t``\ は
   0 始まりのスピン）の Transfer ファイルも受け付けます（形式の規則と例は UHFk の
   相互作用ファイルの説明を参照）。ファイルの 2 行目は物理軌道の数で、幾何ファイルの
   ``norb``\ と一致しなければなりません。幾何ファイルと相互作用定義ファイルは物理軌道の
   ままで、\ ``mode.enable_spin_orbital = true``\ との併用はエラーです。各行にはエルミート
   共役の相手\ :math:`T_{as,bt}(R) = T_{bt,as}(-R)^*`\ が必要で、相手が欠けている行や複素共役になっていない行は拒否されます。

   RPA は一体項を\ :math:`2N_\text{orbital} \times 2N_\text{orbital}`\ のスピンブロック順で
   持ち、スピン構造を行列から判定します: スピン非依存なら spin-free（7 列ファイルと同じ結果。
   ただし\ ``general``\ の\ ``chiq``\ ではスピン反転対のスロットも計算します。
   :ref:`rpa_which_array`\ を参照）、
   スピン対角で非対称なら spin-diag、スピン非対角（\ :math:`s \ne t`\ ）成分があれば
   spinful です。\ ``calc_scheme = "auto"``\ の判定は 7 列・スピン軌道モードと同じ規則で、
   軌道間ホッピングまたはスピン反転があれば general に昇格します。

   FLEX も行列で判定します。スピンに依存しない Transfer（up-up と down-down のブロックが
   値まで同一で、スピン反転がない）は同等の 7 列ファイルとして読まれ、\ ``calc_scheme = "auto"``\ を
   含め、すべてのスキームとオプションが 7 列ファイルと同じに動作します。スピンに依存する
   Transfer（up-up と down-down のブロックが異なる、またはスピン反転がある）はスピン軌道モードの spinful 経路を
   通り、同じ条件が課されます: ``calc_scheme = "general"``\ と\ ``flex_hartree_fock = true``\ 、
   オンサイトとセル内の相互作用のみ、\ ``longitudinal_bond_channels``\ は不可です。
   このような Transfer とスピン軌道モードでは、FLEX の\ ``calc_scheme = "auto"``\ は
   ``"general"``\ に決まります。

   Extern はこの形式でも物理軌道インデックスで書き、\ :math:`h\sigma^z`\ として、Transfer
   ファイルが持つスピン依存性に加算されます。hwave_sc は現在この形式を受け付けません。
   RPA がこの形式から計算した chi0q / chiq と、FLEX がスピンに依存する Transfer から計算した
   chi0q / chiq には\ ``spin_resolved = True``\ のマーカーが記録され、\ ``chi0q_init``\ は
   7 列の計算・9 列の計算・スピン軌道モードの計算の間で共有できません。別の種類の計算の
   ファイルは拒否されます（軌道数 2N のスピン非依存模型と同じ配列の形になるためです）。
   FLEX がスピンに依存しない Transfer を読んだ計算は 7 列の計算として扱われ、同じ 9 列ファイルでの
   RPA の計算ではなく、7 列の計算と\ ``chi0q_init``\ を共有します。

-  **スピン軌道モードでの Extern。**\ ``mode.enable_spin_orbital = true``\ の場合も、
   Extern ファイルは\ **物理**\ 軌道インデックスで書きます。各\ :math:`R`\ について
   :math:`N_\text{orbital} \times N_\text{orbital}`\ 行列であり、インデックスは
   1〜\ :math:`N_\text{orbital}`\ （幾何\ ``norb``\ の半分）、ヘッダの2行目は
   :math:`N_\text{orbital}`\ です。Transfer ファイルのスピン軌道インデックス
   1〜\ :math:`2 N_\text{orbital}`\ は\ **使いません**\ 。
   1〜\ :math:`N_\text{orbital}`\ の範囲外のインデックス、または別の軌道数を宣言する
   ヘッダはエラーとして拒否されます（そのような行を黙って捨てることはありません）。

   スピン依存性は\ :math:`\sigma^z`\ から来ます。前項と同じく
   :math:`\alpha = 0, \ldots, N_\text{orbital}-1`\ を物理軌道インデックスとします
   （Extern ファイル上のインデックスは\ :math:`\alpha + 1`\ ）。\ ``coeff_extern``\ 倍されたエントリ
   :math:`H_{\alpha\alpha}(0) = h`\ は、軌道\ :math:`\alpha`\ の上向きスピンの準位を
   :math:`+h`\ 、下向きスピンの準位を\ :math:`-h`\ だけずらします。したがって
   :math:`h > 0`\ では下向きスピンが有利になり、フィリング一定のもとでその占有数が増え、
   :math:`S^z`\ は負になります。

   同じ磁場は Transfer ファイルに、インデックス\ :math:`2\alpha + 1`\ に\ :math:`+h`\ 、
   インデックス\ :math:`2\alpha + 2`\ に\ :math:`-h`\ のオンサイト項として書くこともできます
   （1始まりの Transfer ファイル上のインデックス。\ :math:`\alpha`\ は上と同じく0始まり）。
   どちらか一方の方法だけを使ってください。両方書くと磁場が足し合わされます。

   ``coeff_extern``\ の既定値は 0.0 なので、\ ``[mode.param] coeff_extern``\ を
   （例えば 1.0 に）設定するまで Extern ファイルは効きません。
