.. highlight:: none

.. _Subsec:chiq_rpa:

chiq, chi0q
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

感受率行列および既約感受率行列の計算結果を Numpy zip 形式で出力します。
ファイル名は、環境設定ファイルの中の\ ``file.output``\ セクションでキーワード\ ``chiq``\ および\ ``chi0q``\ を用いて指定された文字列(以下\ ``chiq_str``\ と記述)を用いて、\ ``chiq_str.npz``\ という名前で出力されます。

ファイルの内容は、以下のキーにバインドされる複数の配列データからなります。

- ``chiq``\ または\ ``chi0q``:

  感受率行列または既約感受率行列のデータ。データ形式は以下の節で説明します。

- ``momentum_convention``:

  フーリエ符号の来歴マーカー\ ``"e_plus_ikR"``\ （バージョン 2.0 以降）。運動量
  ラベルは\ :math:`M(k) = \sum_R M(R) e^{+ikR}`\ に従います。異なる値を
  記録したファイルはローダが拒否します。このフィールド導入前のファイル
  は、内容が\ :math:`q \to -q`\ に対して要素毎に偶（両規約が一致する
  場合）のときに限り受理されます。

- ``freq_index``:

  出力する松原振動数の値または範囲はパラメータ\ ``matsubara_frequency``\ で指定されます。出力データの配列インデックスと、実際の松原振動数のラベルの対応付けを\ ``freq_index``\ に格納します。RPA は、デフォルトではゼロ振動数だけを出力するので、振動数軸の長さは 1、\ ``freq_index``\ は\ ``[Nmat/2]``\ です。\ ``Nmat``\ の値は\ ``nmat``\ に格納します。

- ``wavevector_unit``\ および\ ``wavevector_index``:

  波数ベクトルの情報を格納します。詳細は\ :ref:`UHFk の出力ファイル<Subsec:eigen_uhfk.dat>`\ を参照してください。

  ``chi0q_init``\ または\ ``hwave_sc``\ で\ ``chi0q``\ を再利用するときは、
  保存時と同じ波数格子と行の順序を使ってください。\ ``wavevector_index``\ が
  ある場合、各軸の格子数を法として、現在の FFT 格子の C 順序（最後の軸が
  最も速く変化）と一致する必要があります。副格子を使う場合は折り畳み後の
  格子で比較します。例えば\ :math:`32 \times 32`\ と\ :math:`64 \times 16`\ では
  点の数は同じでも波数が異なります。格子を変更したら再計算してください。
  この添字情報がない旧形式のファイルでは、行の順序は検査できません。

- ``index_convention``:

  スピン軌道の軸が spin*norb+orb（スピンブロック）順で並んでいることを示す文字列マーカー(常に\ ``"spin_block"``)です。これは UHFk のインターリーブ(2*orb+spin)出力とは異なります。このマーカーを持たない\ ``chi0q``\ ファイル(1.0.x で出力されたファイルなど)は、スピン軌道モードで再読み込みする際に拒否されます。軸の並び順そのものは 1.0.x と同じです。変わったのは Transfer ファイルのインデックスの順序です(\ :ref:`RPA スピン軌道入力の移行 <rpa_so_index_migration>`\ を参照)。

- ``spin_orbital``:

  真偽値のマーカー\ ``spin_orbital = True``\ です。\ ``enable_spin_orbital = true``\ の計算だけが書き込みます。スピン軌道でない計算はこのキーを書き込まないため、そのファイルのメンバーはマーカー導入前と同じです。chi0q を読み込むスピン軌道の計算（\ ``chi0q_init``\ 、またはメモリ上で引き継いだ chi0q）は、マーカーを付与するのではなく引き継ぎます。読み込んだ chi0q が\ ``spin_orbital = True``\ を持つ場合に限り\ ``spin_orbital = True``\ を書き込みます。マーカーのない chi0q の場合は計算を続けますが、マーカーは書き込みません（INFO メッセージで通知します）。\ ``spin_orbital = False``\ または不正なマーカーの場合は、計算前にエラーで停止します。\ ``index_convention``\ マーカーはすべての計算が書き込むため、軌道数が偶然一致する非スピン軌道ファイル(:math:`2N`\ 軌道とスピン付き\ :math:`N`\ 軌道)とスピン軌道ファイルを区別できません。スピン軌道モードで\ ``chi0q_mode = "load"``\ を指定した\ ``hwave_sc``\ は\ ``spin_orbital = True``\ を要求し、これを持たないファイルを拒否します。このマーカーの導入前に出力されたファイルはこのキーを持たないため、その用途には再生成が必要です。逆に、\ ``enable_spin_orbital``\ を指定しない\ ``hwave_sc``\ は、\ ``spin_orbital = True``\ （または不正なマーカー）をもつファイルを計算前に拒否します。\ ``[mode] enable_spin_orbital``\ を有効にするか、非スピン軌道の計算でファイルを作り直してください。

- ``coeff_tail``:

  感受率の計算時に使用された\ ``coeff_tail``\ パラメータ(Matsubara 高周波数裾補正)の値です。裾補正は中程度の\ ``Nmat``\ において\ :math:`\chi_0(\mathbf{q})`\ を\ :math:`O(1)`\ で変えるため、このファイルを読み込む計算(``hwave_sc``\ など)は、自身の\ ``coeff_tail``\ 設定が記録値と異なる場合に警告を出します。事前計算した\ ``chi0q_init``\ ファイルをそのまま出力する場合には入力ファイルの値が引き継がれます。生成元がこの値を記録していない場合(旧バージョン)、および一様格子の裾補正が適用されない IR 松原基底(``matsubara_basis = "ir"``\ 、densified 出力を含む)での FLEX 出力の場合には、キー自体が省略されます。

- ``tail_endpoint``:

  ``coeff_tail``\ とともに書き込まれる文字列\ ``"branch_mean_v1"``\ です。裾補正での等時刻の点の扱い方を記録します。\ ``coeff_tail``\ がゼロでなく、このマーカーのないファイルは、この扱いを修正する前に出力されたものであり、\ ``chi0q_init``\ としても\ ``hwave_sc``\ の入力としても拒否されます。

- ``spin_resolved``:

  真偽値のマーカー\ ``spin_resolved = True``\ です。9 列形式の\ ``Transfer``\ ファイルを使う計算が書き込みます（\ :ref:`相互作用定義ファイル <Ch:HowToWannier90_rpa>`\ を参照）。RPA モードでは、値によらずファイルの形式で決まります。FLEX は、値がスピンに依存しない 9 列形式のファイルを 7 列形式と同じように扱い、マーカーを書き込みません。\ ``chi0q_init``\ を読む計算は、そのファイルにマーカーがある場合だけマーカーを書き込みます。9 列形式のファイルを使う計算は、マーカーのある\ ``chi0q_init``\ だけを受け付けます。他の計算は、マーカーのあるファイルを拒否します。

- ``fingerprint_version``, ``producer_*``, ``fp_*``, ``prov_*``, ``state_*``:

  ``enable_spin_orbital = true``\ の計算だけが書き込みます。入力と状態点の記録で、\ ``hwave_sc``\ が、ファイルが自身の入力に対応するかどうかを確認するために使います。\ :ref:`sc_so_archive_checks`\ を参照してください。

- ``block_layout``:

  ボンドチャネル付きのスピン軌道 FLEX（\ ``[mode] enable_spin_orbital = true``\ と
  ``[mode.param] longitudinal_bond_channels = true``\ ）だけが書き出します。計算の
  レイアウト\ ``"dense"``\ または\ ``"sz_packed"``\ （0 次元の文字列）です。配列は
  どちらでも密なオンサイトの形で、この経路のファイルにこのキーがなければスピン軌道の
  読み込み側は拒否します（\ :ref:`flex_so_bond_tutorial`\ を参照）。ボンドなしの
  ``hwave_sc``\ の読み込み（\ ``chi0q_mode = "load"``\ と\ ``"flex"``\ ）は、このキーを
  もつアーカイブを拒否します。他の計算はこのキーを書き出しません。

副格子を指定している場合は、出力されるデータは副格子を単位とした感受率の値です。波数ベクトルおよび軌道のインデックスは副格子に読み替えます。
   
``chi0q``\ の出力ファイルは、計算済み既約感受率データとして\ ``file.input``\ セクションの\ ``chi0q_init``\ に指定して使用できます。


.. _rpa_chiq_provenance:

スキームの来歴
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

バージョン 2.0 以降、RPA および FLEX が出力するすべての\ ``chiq``/``chi0q``\ ファイルには、以下の3つの文字列フィールドが 0 次元配列として格納されます（読み込みには\ ``.item()``\ を使用してください）。

- ``calc_scheme``: そのファイルの計算に実際に使用されたスキーム（``reduced`` | ``general``\ ）。
- ``calc_scheme_requested``: 入力で指定された値（``auto`` | ``reduced`` | ``general``\ ）。
- ``scheme_resolution``: どのように決定されたかを示します。閉じた語彙です（変更する場合は出力形式の変更として扱います）: ``explicit``, ``auto:ring_ladder``, ``auto:general_only``, ``auto:no_discarded_content``, ``auto:exact:diagonal_transfer``, ``auto:exact:folded_diagonal``, ``auto:mixed:transfer``, ``auto:mixed:extern``, ``auto:mixed:trans_mod``, ``auto:mixed:green_init``, ``auto:flex_forcing``\ 。

1.0.x で出力されたファイルにはこれらのフィールドはありません。読み込み側でもこれらを必須とはしていません。

``calc_scheme = "general"``\ の FLEX 計算では、出力される全てのアーカイブ
（``chi0q.npz``\ ・\ ``chiq.npz``\ ・\ ``chiq_s.npz``\ ・\ ``chiq_c.npz``\ ・
``sigma.npz``\ ・\ ``green.npz``\ とボンド専用アーカイブ。IR ネイティブ出力と
densified 出力の双方）にさらに2つのフィールドが書き出されます。

- ``flex_second_order``: その計算が用いた有効相互作用の2次カーネル
  （常に\ ``local``\ 。以前の開発版のアーカイブには廃止された\ ``takimoto``\ が
  記録されていることがあります）。0 次元の\ ``<U8``\ 文字列配列として格納されます
  （読み込みには\ ``str(...)``\ または\ ``.item()``\ を使用してください）。
  設定ファイルの\ ``[mode.param]``\ セクションの\ ``flex_second_order``\ 、
  および\ :ref:`flex_second_order_kernel`\ を参照してください。
- ``flex_second_order_schema``: この記録のスキーマ版数。現在は\ ``1``\ です
  （0 次元の\ ``int64``\ ）。

``calc_scheme = "reduced"``\ のアーカイブ、RPA のアーカイブ、および本キーの
導入前（2.0.0 のリリース前の開発版）に出力されたアーカイブには、これらのフィールドは
**ありません** 。フィールドが
無いことがエラーになることはなく、H-wave の読み込み側はそのようなファイルも受理
します。\ ``sigma_init``\ に指定された初期自己エネルギー（シード）が廃止された
``takimoto``\ カーネルで作られている場合も、そのシードは受け付けられ（通常の
シードの検査を通れば初期値としてのみ使われ、各反復は\ ``local``\ で計算されます）、
その旨の WARNING レベルの
警告が1度出力されます（記録自体が無い場合は INFO レベルの情報メッセージが1度
出力されます）。
アーカイブのメンバー一覧（``numpy.load``\ が返すオブジェクトの\ ``files``\ 属性）を
厳密に比較するスクリプトでは、この2つの名前が増えることを許容してください。

**サイト上の FLEX 計算の静的 RPA 極。** ボンドチャネルを使わない FLEX 計算の最終反復が
静的 RPA 極を越えているときに限り、dress した感受率のアーカイブ（\ ``chiq_s.npz``\ 、
``chiq_c.npz``\ 、結合した\ ``chiq.npz``\ 。スピン軌道の計算は\ ``[file.output] chiq``\ を
設定したときだけ\ ``chiq.npz``\ を書きます）に\ ``rpa_past_pole``\ （0 次元の\ ``bool``\ の True）、
``rpa_pole_indicator_<channel>``\ （0 次元の\ ``float64``\ ）、\ ``rpa_pole_q_<channel>``\
（\ ``float64``\ の\ ``(3,)``\ ）も加わります。\ ``<channel>``\ は\ ``spin``\ と\ ``charge``\ 、
または\ ``spinful``\ です。\ ``chi0q.npz``\ 、\ ``green.npz``\ 、\ ``sigma.npz``\ には書きません。
:ref:`bond_rpa_pole`\ を参照してください。

.. _rpa_chiq_pair_space:

コンパクトなペア空間レイアウト（general FLEX）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

同一サイトのペア空間（\ ``[mode.param] flex_pair_space``\ 、\ :ref:`flex_pair_space`\ を
参照）で解く general スキームの FLEX 計算は、\ ``[file.output] chi_full = true``\ で
なければ\ ``chi0q.npz``\ 、\ ``chiq_s.npz``\ 、\ ``chiq_c.npz``\ と結合した
``chiq.npz``\ をコンパクトなレイアウトで書き出します。

.. warning::

   複数サイトおよび畳み込みの general FLEX の計算は、デフォルトでこの4軸の
   コンパクトなアーカイブを書き出します。general と reduced のレイアウトを
   ``ndim == 6``\ で見分けるスクリプトは、これに対して\ **失敗せず**\ （どちらも4軸）、
   誤った要素を黙って足し合わせます。代わりに\ ``chi_orbital_layout == "pairs"``\ を
   調べてください。対処法は、\ ``[file.output] chi_full = true``\ （FLEX の
   反復計算は変わりません。書き出しのために全空間の感受率を再構成するので、全空間の
   :math:`\chi_0`\ 1回分の計算と全サイズのメモリを要します。また、それを読む動的な
   ``hwave_sc``\ の計算には全レイアウト分のメモリが必要になります）、\ ``hwave.results``
   （\ ``read_spin_charge``\ ）、または\ :ref:`flex_pair_space`\ に示した
   ``pair_index``\ による密度ブロックの取り出しです。畳み込んだ計算を\ ``hwave_sc``\ で
   読む場合、\ ``orbital_site``\ なしの全レイアウトのアーカイブはコンパクトなものとは
   異なる扱いになります（\ :ref:`sc_pair_space_archives`\ ）。

このとき配列\ ``chi0q``\ 、
``chiq_s``\ 、\ ``chiq_c``\ は同一サイトのペアの集合\ :math:`P`\ のブロックだけを持ち、
形状は\ ``(nmat, nvol, norb, norb, norb, norb)``\ ではなく\ ``(nmat, nvol, n, n)``
（\ :math:`n = |P|`\ ）です。アーカイブには次のメンバーが入ります。

- ``chi_orbital_layout``: ``"pairs"``\ （\ ``"acbd"``\ の代わり）。
- ``pair_index``: ``int64``\ の配列\ ``(n, 2)``\ 。\ ``i``\ 行目はブロックの
  ``i``\ 番目の行と列の軌道ペア\ ``(a, a')``\ で、\ ``a * norb + a'``\ の昇順に
  並びます。要素\ ``[l, q, i, j]``\ は全レイアウトの要素\ ``[l, q, a, a', b, b']``\ で、
  ``(a, a') = pair_index[i]``\ 、\ ``(b, b') = pair_index[j]``\ です。
- ``pair_site_labels``: ``int64``\ の配列\ ``(norb,)``\ 。\ :math:`P`\ を定めた
  （畳み込み後の）各軌道のサイトラベルで、\ :math:`P`\ はラベルの等しい軌道の
  ペアすべてです。畳み込んだ計算では、軌道\ ``r * norb_orig + a``\ のラベルは
  ``r * nsite + orbital_site[a]``\ （\ ``nsite = max(orbital_site) + 1``\ 。キーが
  なければ\ ``nsite = 1``\ でラベルは\ ``r``\ ）です。
- ``norb``: ``int64``\ のスカラーで、（畳み込み後の）軌道数。
- ``pair_space_version``: ``int64``\ のスカラーで、現在は\ ``1``\ 。

IR ネイティブのアーカイブ（\ ``matsubara_basis = "ir"``\ で
``write_densified = false``\ ）では、全レイアウトと同じく先頭の軸はボソンの IR
ノードの数です。

その他のメンバー（振動数、波数、\ ``chi_convention``\ 、来歴のフィールド、極を
越えた場合の\ ``rpa_pole_*``\ フィールド）は変わりません。\ :math:`P \times P`\ の外の
感受率はゼロではなく、計算されていないだけなので、ブロックをゼロで埋めてはいけません。
``[file.output] chi_full = true``\ とすると全レイアウトで書き出します。\ ``hwave_sc``\ と
``hwave.results``\ は両方のレイアウトを読みます。RPA ソルバーはコンパクトな
``chi0q_init``\ を拒否します。以前の H-wave は未知のレイアウトまたは配列の形状で
停止します。


chi0q のデータ形式
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RPA が出力する\ ``chi0q``\ のデータ形式は、一体項と\ ``mode.calc_scheme``\ の値で決まります。
一体項をスピンの添字なしで与えた場合は、\ ``Extern``\ ファイルの有無によって下記の最初の2つのどちらかになります。
スピンの添字付きで与えた場合（\ ``enable_spin_orbital = true``\ 、9 列形式の\ ``Transfer``\ ファイル、\ ``trans_mod``\ 、\ ``green_init``\ ）は、
入力キーではなく、外場を含めた行列\ :math:`H_{\tilde\alpha\tilde\beta}(k)`\ から判定します。このとき、\ :math:`10^{-8}\,T`\ より小さいスピン混成の要素とスピン間の差はゼロとみなします。
FLEX の出力ファイルについては、本節の最後で説明します。

- スピン非依存 (spin-free):

  スピンの添字がなく\ ``Extern``\ ファイルもない場合、または\ :math:`H_{\tilde\alpha\tilde\beta}(k)`\ がスピンについて対角で、両スピンで等しい場合です。スピンに依存しない既約感受率行列を出力します。

  - ``calc_scheme = general``\ の場合、データ配列は\ ``ndarray(l,q,a,ap,b,bp)``\ （全レイアウト）で、インデックスは以下のとおりです。同一サイトのペア空間で解く general FLEX の計算は、\ ``chi_full = true``\ でなければ代わりにコンパクトな\ ``ndarray(l,q,i,j)``\ と\ ``chi_orbital_layout = "pairs"``\ を書き出します（\ :ref:`rpa_chiq_pair_space`\ を参照）

    - ``l``: 松原振動数のラベル。インデックスとラベルの対応は前述の\ ``freq_index``\ で与えられます。

    - ``q`` : 波数ベクトルのインデックス\ :math:`[q_x\ q_y\ q_z]`\ を1次元化したインデックスで、\ :math:`q = q_z + N_z \cdot (q_y + N_y \cdot q_x)`\ となります。

    - ``a``, ``ap``, ``b``, ``bp``\ はスピンを含まない軌道インデックス\ :math:`\alpha`, :math:`\alpha^\prime`, :math:`\beta`, :math:`\beta^\prime`\ に対応します。

  - ``calc_scheme = reduced``\ の場合、データ配列は\ ``ndarray(l,q,a,b)``\ です。インデックスの意味は上記と同じです。

- スピン対角 (spin-diagonal):

  スピンの添字がなく\ ``Extern``\ ファイルを与えた場合（\ ``coeff_extern = 0``\ でも同じ）、または\ :math:`H_{\tilde\alpha\tilde\beta}(k)`\ がスピンについて対角で、両スピンで異なる場合です。既約感受率行列の spin up/down 成分を出力します。

  - ``calc_scheme = general``\ の場合、データ配列は\ ``ndarray(s,l,q,a,ap,b,bp)``\ となります。\ ``s = 0 (1)``\ はそれぞれ spin up (down) 成分を表し、それ以外のインデックスは上記と同じです。
    
  - ``calc_scheme = reduced``\ の場合、データ配列は\ ``ndarray(s,l,q,a,b)``\ となります。

- スピン依存 (spinful):

  一体項がスピンの添字を持ち、\ :math:`H_{\tilde\alpha\tilde\beta}(k)`\ がスピンを混ぜる場合です。一般化軌道をインデックスとする既約感受率行列を出力します。

  - ``calc_scheme = general``\ の場合、データ配列は\ ``ndarray(l,q,a,ap,b,bp)``\ となります。\ ``a``, ``ap``, ``b``, ``bp``\ はスピンを含む一般化軌道インデックス\ :math:`\tilde\alpha`, :math:`\tilde\alpha^\prime`, :math:`\tilde\beta`, :math:`\tilde\beta^\prime`\ に対応します。

  - ``calc_scheme = reduced``\ の場合、データ配列は\ ``ndarray(l,q,a,b)``\ となります。\ ``a``, ``b``\ はスピンを含む一般化軌道インデックス\ :math:`\tilde\alpha`, :math:`\tilde\beta`\ に対応します。

FLEX の計算が出力するファイルは、次の点が上記と異なります（\ :ref:`FLEX のチュートリアル <flex_sigma_npz>`\ の「出力ファイル形式」と\ :ref:`flex_so_output_files`\ も参照してください）。

- 振動数軸は、デフォルトで\ ``Nmat``\ 個すべてのボソン振動数を含みます。

- ``enable_spin_orbital``\ を指定せず、値がスピンに依存する 9 列形式の\ ``Transfer``\ ファイルも使わない場合（\ ``Extern``\ ファイルを使う\ ``reduced``\ の計算を含みます）、\ ``chi0q``\ は、\ ``general``\ では軌道についての\ ``ndarray(l,q,a,ap,b,bp)``\ （または\ :ref:`rpa_chiq_pair_space`\ のコンパクトなレイアウト）、\ ``reduced``\ ではスピンを含む一般化軌道インデックス\ :math:`\tilde\alpha`\ についての\ ``ndarray(l,q,a,b)``\ です。

- 同じ場合に、相互作用を取り入れた感受率は\ ``chiq_s``\ （スピン）と\ ``chiq_c``\ （電荷）で、形状は\ ``chi0q``\ と同じです。それぞれ\ ``chiq_s.npz``\ と\ ``chiq_c.npz``\ に出力され、キーワード\ ``chiq``\ のファイルにはその両方が入ります。配列\ ``chiq``\ はありません。

- ``enable_spin_orbital``\ を指定した場合（スピンを保存するハミルトニアンも含みます）と、値がスピンに依存する 9 列形式の\ ``Transfer``\ ファイルを使う場合、\ ``chi0q``\ はスピン依存 (spinful) の形で、キーワード\ ``chiq``\ のファイルには同じ形状の配列\ ``chiq``\ が1つ入ります。\ ``chiq_s``\ と\ ``chiq_c``\ は出力されません。

- 反復を行わない計算（\ ``IterationMax = 0``\ ）は、感受率のファイルを出力しません。


chiq のデータ形式
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

RPA が出力する\ ``chiq``\ のデータ形式は\ ``calc_scheme``\ パラメータの値によって以下の形をとります。

- ``calc_scheme = general``\ の場合、データ配列は\ ``ndarray(l,q,a,ap,b,bp)``\ となります。\ ``a``, ``ap``, ``b``, ``bp``\ はスピンを含む一般化軌道インデックス\ :math:`\tilde\alpha`, :math:`\tilde\alpha^\prime`, :math:`\tilde\beta`, :math:`\tilde\beta^\prime`\ に対応します。これは全レイアウト（FLEX のアーカイブでは\ ``chi_orbital_layout = "acbd"``\ ）です。同一サイトのペア空間で解く general FLEX の計算は、\ ``chi_full = true``\ でなければ代わりにコンパクトな\ ``ndarray(l,q,i,j)``\ と\ ``chi_orbital_layout = "pairs"``\ を書き出します（\ :ref:`rpa_chiq_pair_space`\ を参照）。

- ``calc_scheme = reduced``\ の場合、データ配列は\ ``ndarray(l,q,a,b)``\ となります。\ ``a``, ``b``\ はスピンを含む一般化軌道インデックス\ :math:`\tilde\alpha`, :math:`\tilde\beta`\ に対応します。

``chiq``\ は縦方向（ring）の感受率です。\ ``calc_scheme = general``\ では添字の対がスピン非対角となるスロットを持ちます。\ ``reduced``\ は密度対の成分のみを格納するためそのようなスロットを持ちません。一体項の入力がスピンの添字を持たない場合（\ ``trans_mod``\ や\ ``green_init``\ がスピンを混ぜる場合を除く）、これらのスロットは **計算されません** 。同スピンのスロットしか作られず、残りは恒等的にゼロのままです。このゼロを横方向応答の計算結果として読まないでください。一体項をスピンの添字付きで与えた場合（\ ``enable_spin_orbital``\ 、または 9 列形式の\ ``Transfer``\ ファイル）は、ハミルトニアンがスピンを混ぜるかどうかによらず計算されます。例外は\ ``chi0q_init``\ でスピン対角なバブルを与えた場合で、ゼロのままとなり警告が出力されます。横感受率として使う配列は\ ``chiq_pm``\ です。横方向チャネルの求め方は\ :ref:`アルゴリズム<rpa_which_array>`\ を参照してください。

.. admonition:: ``calc_scheme = "squashed"``\ からの移行（2.0 で削除）
   :class: note

   ``squashed``\ は\ ``reduced``\ と同じ感受率を数倍のコストで計算しており、
   その8軸出力のうちスピン添字の対が異なるスロットは構造的にゼロでした。
   この設定は現在、起動時にエラーで失敗します。\ ``calc_scheme = "reduced"``
   を使用してください。

   旧形式の8軸ファイルを読み込む解析スクリプトは、以下のように変換できます::

       chiq8 = data["chiq"]           # (l, q, s1, s2, a, s3, s4, b)
       l, q, _, _, norb, _, _, _ = chiq8.shape
       nd = 2 * norb
       chiq4 = np.zeros(chiq8.shape[:2] + (nd, nd), dtype=chiq8.dtype)
       for s1 in (0, 1):
           for s3 in (0, 1):
               chiq4[:, :, s1*norb:(s1+1)*norb, s3*norb:(s3+1)*norb] = \
                   chiq8[:, :, s1, s1, :, s3, s3, :]

   対の対角成分（``s1 == s2``\ 、``s3 == s4``\ ）のスロットのみがデータを持ち、
   8軸配列の他のスロットはすべて厳密にゼロです。旧\ ``squashed``\ 実行で
   生成された感受率ファイルは、\ ``reduced``\ の下で\ ``chi0q_init``\ として
   引き続き読み込めます。ただし他の旧ファイルと同様の来歴検証（例えば
   ``momentum_convention``\ マーカー）を経る必要があります。両スキームは
   常に同一のバブル表現を共有していたためです。

``calc_type = ring+ladder``\ の場合、\ ``chiq``\ ファイルには配列\ ``chiq_pm``\ も追加で格納されます。これは横感受率\ :math:`\chi_{+-}(q)`\ を保持します。配列形式は\ ``ndarray(l,q,a,ap,b,bp)``\ で、\ ``a``, ``ap``, ``b``, ``bp``\ はスピン自由度を含 **まない** 軌道インデックス\ :math:`\alpha`, :math:`\gamma`, :math:`\beta`, :math:`\delta`\ です（スピン構造は\ :math:`+-`\ のラベルで既に定まっているため）。したがって、対応する軸が一般化（スピン軌道）インデックスを走る\ ``chiq``\ よりも小さい配列になります。縦方向の\ ``chiq``\ はラダーの有無に影響されません。同一の入力に対して\ ``calc_type = ring``\ の結果とビット単位で一致します。

``transverse_bond_channels = true``\ （\ ``calc_type = "ring+ladder"``\ ）の場合、\ ``chiq``\ ファイルには
``chiq_pm``\ の代わりに、ボンド分解した静的な横感受率が格納されます。ボンドチャネル数を
:math:`B`\ （チャネル0はオンサイトで、\ :math:`\pm R`\ は別々に数えます）とします。

- ``chiq_pm_bond_static``: 複素\ ``ndarray(q, I, J)``\ 。添字は、チャネル\ :math:`m`\ と軌道についての
  :math:`I = m\, n_{\rm orb}^2 + a\, n_{\rm orb} + b`\ です
  （\ ``transverse_bond_index_order``\ にこの規則が文字列として記録されます）。
- ``chiq_pm_static``: その\ :math:`(m = 0, m' = 0)`\ ブロック。複素\ ``ndarray(q, a, ap, b, bp)``\ 。
- ``transverse_bond_delta_r``\ （整数\ ``(B, 3)``\ の変位）、
  ``transverse_bond_reverse``\ （整数\ ``(B,)``\ 、\ :math:`-R`\ のチャネル）、
  ``transverse_bond_max_shells``\ （整数、指定しない場合は\ ``-1``\ ）、
  ``transverse_spatial_shape``\ 、\ ``transverse_q_convention``\ 、
  ``transverse_spin_mode``\ 、\ ``transverse_normalization``\ 、
  ``transverse_output_kind``\ （\ ``"bond_static"``\ ）、
  ``transverse_bond_schema_version``\ （\ ``2``\ ）。

``longitudinal_bond_channels = true``\ （実験的機能、\ ``calc_type = "ring"``\ 、
:ref:`rpa_longitudinal_bond`\ を参照）の場合、\ ``chiq``\ ファイルにはボンド分解した
縦方向のオブジェクトが\ ``longitudinal_bond_``\ 接頭辞の下に追加で格納されます。
ファイル内の配列\ ``chiq``\ は上書き **されません** 。標準（Hartree のみ）の ring の
結果のままで、交換交差を含めた静的感受率は新しいキーの下にのみ格納されます。
ボンドチャネル数を\ :math:`B`\ （チャネル0はオンサイト\ :math:`R = 0`\ ）、
:math:`n_d = n_{\rm orb}^2`\ 、\ :math:`N_D = B\, n_d`\ として、

- ``longitudinal_bond_chi_s``\ 、\ ``longitudinal_bond_chi_c``\ : ドレスされた静的
  スピン・電荷感受率。複素\ ``ndarray(q, I, J)``\ で、ボンド優先の添字は
  :math:`I = m\, n_d + l_1 n_{\rm orb} + l_2`\ 、
  :math:`J = m'\, n_d + l_3 n_{\rm orb} + l_4`\ です
  （\ ``longitudinal_bond_index_order``\ にこの規則が文字列として記録されます）。
- ``longitudinal_bond_chiq_s_static``\ 、\ ``longitudinal_bond_chiq_c_static``\ :
  その\ :math:`(m = 0, m' = 0)`\ ブロック。軌道添字の複素\ ``ndarray(q, a, b, c, d)``\ で、
  標準の ring の静的スピン・電荷チャネルにオフサイト交換交差を含めたものに相当します。
- ``longitudinal_bond_delta_r``\ （整数\ ``(B, 3)``\ の変位。チャネル0が先頭）、
  ``longitudinal_bond_reverse``\ （整数\ ``(B,)``\ 、\ :math:`-R`\ のチャネル）、
  ``longitudinal_bond_spatial_shape``\ （整数\ ``(3,)``\ 、\ ``CellShape``\ ）、
  ``longitudinal_bond_q_convention``\ （文字列:
  ``q = 2*pi*(n_x/N_x, n_y/N_y, n_z/N_z), C-order flattened``\ ）、
  ``longitudinal_bond_spin_mode``\ （文字列、\ ``spin-free``\ ）、
  ``longitudinal_bond_normalization``\ （文字列:
  ``chi_bar = -(T/N) sum_k G G, per site``\ ）、
  ``longitudinal_bond_types``\ （文字列配列。\ ``CoulombInter, Hund, Ising``\ の
  3種で、宣言の有無によらずボンドブロックを構成する種類の組。未宣言の種類の
  ブロックはゼロ。RPA モードでオフサイトの\ ``Exchange``\ が宣言されている場合は
  その後ろに\ ``Exchange``\ が加わります）、\ ``longitudinal_bond_max_shells``\ （整数。未指定なら\ ``-1``\ ）、
  ``longitudinal_bond_cond_min_s`` / ``longitudinal_bond_cond_min_c``\ （浮動小数。
  スピン／電荷の RPA 分母の\ :math:`q`\ にわたる最小の条件数スコア。不安定性の
  下限に達すると実行は拒否されます。\ ``longitudinal_bond_guard_freqs = "static"``\ の
  場合はゼロ振動数スライスのみにわたる最小値を報告します）、
  ``longitudinal_bond_schema``\ （整数、\ ``2``\ 。issue #232 のボンド配置の
  修正より前は\ ``1``\ で、そのときチャネル\ ``m``\ には\ ``-delta_r[m]``\ では
  なく\ ``+delta_r[m]``\ で宣言された行が入っていました。キーと配列の形状は
  同じで、H-wave の読み込み処理はこの刻印を検査しません。外部での後処理のための
  ものです）。

``mode = "FLEX"``\ で\ ``longitudinal_bond_channels = true``\ の場合（:ref:`flex_bond_hf`\ の
Hartree-Fock FLEX）、同じ16個のキーは **最後の** 自己無撞着写像を記述し
（``longitudinal_bond_source = "last_map"``\ ）、\ ``[file.output] chiq``\ が
指定されていれば結合\ ``chiq``\ ファイルに、なければ常に存在する\ ``chiq_s``\ ファイルに
書き出されます（この場合、電荷チャネルの静的キーも\ ``chiq_s.npz``\ の中にあります。
INFO ログにその旨が出力されます）。このアーカイブにはさらに
``longitudinal_bond_guard_freqs``\ （文字列。\ ``"all"``\ または\ ``"static"``\ 。
ボンド分解したドレッシングの条件数ガードが検査する振動数の範囲）、
``longitudinal_bond_cond_tol``\ （浮動小数点数。そのガードが
``longitudinal_bond_cond_min_s`` / ``_c``\ を判定した条件数の下限値。
``[mode.param] longitudinal_bond_cond_tol``\ ）、
``longitudinal_bond_device``\ （文字列。\ ``"cupy"``\ または\ ``"numpy"``\ 。
ボンド分解した解法を実行したバックエンド）、\ ``longitudinal_bond_nb``\ （整数。
実際に使用された振動数バッチ幅）、\ ``longitudinal_bond_guard_method``\
（文字列。\ ``"svd"``\ または\ ``"interval"``\ 。条件数ガードが各ブロックを
どう判定したか -- \ ``"svd"``\ は全ての判定対象ブロックをホストで分解し、
``"interval"``\ はデバイス上で全ブロックの条件数を範囲で評価し、最小値に
なり得るブロックのみを厳密に分解します。出力は\ ``"svd"``\ と完全に一致
します。GPU の既定は\ ``"interval"``\ 、CPU の既定は\ ``"svd"``\ ）、
``longitudinal_bond_guard_exact_blocks_total``\ （整数。ソルブ全体を通じて
厳密に分解されたブロック数の累計）、\ ``longitudinal_bond_guard_exact_blocks_max``\
（整数。いずれか1回の反復で厳密に分解されたブロック数の最大値）、
``longitudinal_bond_guard_blocks_per_iteration``\ （整数。1回の反復で
ガードが判定対象とするブロック数 -- 上記2つのカウントの分母）が
格納されます。最終マップが静的 RPA 極を越えたときに限り、
``longitudinal_bond_rpa_past_pole``\ （\ ``True``\ ）、\ ``longitudinal_bond_rpa_pole_indicator_spin``\ /
``_charge``\ （実数）、\ ``longitudinal_bond_rpa_pole_q_spin``\ / ``_charge``\ （実数\ ``(3,)``\ 、
逆格子ベクトル単位）も格納されます（\ :ref:`bond_rpa_pole`\ ）。そのような計算の通常の\ ``chi0q``\ ・\ ``chiq_s``\ ・
``chiq_c``\ 配列は、ボンド分解した量の全ボソン振動数における
:math:`(m = 0, m' = 0)`\ ブロックです。\ ``flex_hartree_fock = true``\ の計算の全ての
アーカイブ（``chi0q``\ ・\ ``chiq_s``\ ・\ ``chiq_c``\ ・\ ``chiq``\ ・\ ``sigma``\ ・
``green``\ 。ボンドゲートは Hartree-Fock 項を必要とするため、
``longitudinal_bond_channels = true``\ の計算もすべて含まれます）
には来歴ブロック\ ``scf_converged``\ ・\ ``scf_iterations``\ ・
``map_iteration``\ ・\ ``state_iteration``\ ・\ ``scf_sigma_residual``\ ・
``scf_green_residual``\ ・\ ``scf_component_residual``\ ・\ ``payload_kind``
（感受率は\ ``"last_map"``\ 、\ ``sigma`` / ``green``\ は\ ``"final_state"``\ ）・
``hf_density_error``\ （そのペイロードが記述する状態の密度閉包誤差。
``hf_density_source``\ 付き）・\ ``density_target_enforced``\ ・
``flex_guard_policy``\ （文字列。\ ``"refuse"``\ または\ ``"warn"``\ 。
``[mode.param] flex_guard_policy``\ で指定した設定）・
``flex_guard_violations``\ （整数。\ ``"warn"``\ で通過させたガード違反
**事象** の件数。反復の回数ではなく、等時刻密度の検査については1反復に
つき1件、ボンドのガードについては該当する（チャネル, ボソン振動数,
:math:`q`\ 点）ごとに1件を数えるため、1回の反復が複数件を寄与すること
があります。違反がなければ\ ``0``\ で、最初の違反で停止する
``"refuse"``\ では常に\ ``0``\ ）が含まれます。
``longitudinal_bond_output_full = true``\ の場合、専用アーカイブ
（``[file.output] longitudinal_bond``\ 、デフォルト\ ``longitudinal_bond.npz``\ ）に
``bond_archive_schema``\ （``3``\ 。issue #232 のボンド配置の修正より前は
``2``\ 、以下のボンド分解した動的 Eliashberg 対形成ソルバーが追加される前は
``1``\ です。この段落末尾の注を参照）、
動的な\ ``chi_s_w``\ と\ ``chi_c_w``
（``ndarray(l, q, I, J)``\ 、\ ``freq_axis = "bosonic l -> 2l - nmat"``\ ）、
瞬時のボンドバーテックス\ ``S_bond``\ と\ ``C_bond``\ （複素\ ``ndarray(nvol,
ND, ND)``\ 。``chi_s_w`` / ``chi_c_w``\ と同じボンド優先の配置）と\ ``norb``\ 、
``beta``\ ・\ ``T``\ ・\ ``nmat``\ ・\ ``cell_shape``\ ・運動量規約マーカー・
``index_order``\ ・\ ``delta_r``\ ・\ ``reverse``\ ・\ ``types``\ 、16個の静的キー、
``longitudinal_bond_guard_freqs``\ ・\ ``longitudinal_bond_cond_tol``\ ・
``longitudinal_bond_device``\ ・
``longitudinal_bond_nb``\ ・\ ``longitudinal_bond_guard_method``\ ・
``longitudinal_bond_guard_exact_blocks_total``\ ・
``longitudinal_bond_guard_exact_blocks_max``\ ・
``longitudinal_bond_guard_blocks_per_iteration``\ 、来歴ブロックが格納されます。これらの配列を重複して
持つファイルは他にありません。\ ``S_bond``\ と\ ``C_bond``\ は、下記の
ボンド分解した動的 Eliashberg 対形成ソルバーが\ ``chi_s_w`` / ``chi_c_w``
に加えて必要とする入力です。旧バージョンで書き出されたアーカイブ
（``bond_archive_schema = 1``\ 、``S_bond`` / ``C_bond`` / ``norb``\ を
含まない）は、そのソルバーによって、このバージョンでの再計算を求める
メッセージとともに拒否されます。スキーマ1の各キーの値と意味は
スキーマ2でも変わりません。また、スキーマ3はスキーマ2と同じキーと配列の形状を
もちます。スキーマ2のアーカイブは、各オフサイト行を
トランスファーの行とは逆向きのボンドのチャネルに置いていました。対形成
ソルバーは、相互作用が実行時の格子上で\ :math:`R \to -R`\ について対称で
ないオフサイト行を宣言している場合には、FLEX の再計算を求めるメッセージとともに
これを拒否し、それ以外では受け付けます。

アーカイブには\ ``[mode.param] longitudinal_bond_output_layout``\ で選択した
ディスク上のレイアウトを表す\ ``bond_archive_layout``\ （文字列）も記録されます。
デフォルトの\ ``"npz"``\ レイアウトでは\ ``chi_s_w``\ と\ ``chi_c_w``\ はこの単一
ファイル内に格納されます。\ ``"sidecar"``\ レイアウトでは、2つのチャネルメンバーは
代わりにインデックスの隣に素の\ ``.npy``\ ファイル（``<name>_chi_s_w.npy``\ および
``<name>_chi_c_w.npy``\ ）として書き出され、このファイルからは省かれます。
その代わりに\ ``chi_s_w_file``\ と\ ``chi_c_w_file``\ （文字列。sidecar の
ベース名で、インデックスのあるディレクトリからの相対で解決されます）が
格納されます。後処理はこれらの\ ``.npy``\ ファイルをメモリマップし、振動数
バッチを1つずつ読み込むため、大きなチャネルメンバー全体がメモリに常駐する
ことはありません。\ ``bond_archive_layout``\ メンバーを持たないアーカイブ
（このフィールドが存在する前に書き出されたもの）は\ ``"npz"``\ として読み込まれます。
``IterationMax = 0``\ では写像は実行されず、最後の写像に属するアーカイブは全て省略され
（INFO ログに一覧が出ます）、初期状態の\ ``sigma``\ ・\ ``green``\ ・\ ``energy``\ のみが
書き出されます。

**スピン軌道ボンドアーカイブ（スキーマ 4）。** ``[mode] enable_spin_orbital = true``\ 、
``longitudinal_bond_channels = true``\ 、\ ``longitudinal_bond_output_full = true``\ （アーカイブの
対となる\ ``[file.output] green``\ が必要）では、同じ\ ``[file.output] longitudinal_bond``\ の
ファイルは別のアーカイブになります。\ ``bond_archive_schema = 4``\ 、\ ``spin_orbital =
True``\ です。追加の感受率パス1回で求めた\ **最終**\ の Green 関数（最後の SCF 反復ではない）の
:math:`\chi_B`\ である\ ``chi_w``\ と、\ ``Gamma_bond``\ を、\ ``block_layout``\ が記録する
密（\ ``chi_w``\ 、\ ``Gamma_bond``\ ）または\ :math:`S_z`\ パック（\ ``chi_w@0``\ 、
``chi_w@+1``\ 、\ ``chi_w@-1``\ 、\ ``Gamma_bond``\ も同様）のレイアウトで持ちます。
``"sidecar"``\ のレイアウトでは\ ``chi_w``\ のブロックはファイル
``<block>.<archive_nonce>.npy``\ で、\ ``<block>_file``\ がその名前を、
``<block>_nbytes``\ がその大きさを示します。\ ``Gamma_bond``\ は常にインデックスに
置かれます。\ ``green_file``\ はインデックスのディレクトリからの相対パスで対となる
``green.npz``\ を示し、アーカイブの\ ``fp_green``\ はそのファイルのものに等しくなります。
``chi_s_w``\ 、\ ``chi_c_w``\ 、\ ``S_bond``\ 、\ ``C_bond``\ はなく、非スピン軌道の
ボンドの読み込み側はこのアーカイブを拒否します。\ ``hwave_sc``\ のスピン軌道の
動的なボンド経路は、\ ``chi0q_mode = "flex"``\ でこれを読みます
（\ :ref:`sc_so_bond_dynamic`\ ）。デバイスで計算した計算（\ ``gpu = true``\ ）は、
実行メンバー\ ``longitudinal_bond_device``\ 、\ ``longitudinal_bond_guard_method``\ 、
``longitudinal_bond_guard_exact``\ 、\ ``longitudinal_bond_nb``\ 、
``longitudinal_bond_store_resident``\ も書き込みます（ホストでの計算にはありません。
:ref:`flex_so_bond_gpu`\ を参照）。メンバーの一覧、レイアウトの規則、
移動と再実行、書き出しが失敗したときの振る舞いは\ :ref:`flex_so_bond_archive`\ に
あります。


.. _subsec:eliashberg_bond_outputs:

ボンド分解した動的 Eliashberg 対形成の出力
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``longitudinal_bond.npz``\ （スキーマ3、前述）のボンド分解した動的
対形成バーテックスを用いて線形化 Eliashberg 方程式を解く経路は2つ
あります。後処理の\ ``hwave_sc``\ （``[eliashberg] bond_channels =
true``\ と\ ``frequency = "dynamic"``\ ）と、FLEX の計算の最後に
実行される\ ``hwave``\ 自身の経路（``[mode.param]
longitudinal_bond_pairing``\ 。設定リファレンスを参照）です。
ワークフローと具体例は\ :ref:`FLEX チュートリアルのボンド分解
バーテックスによるペアリングの節 <flex_bond_pairing_tutorial>`\ を
参照してください。

**後処理の経路** （``hwave_sc``\ ）。オンサイトの動的ソルバーと
同じ3つのファイル -- ``gap_dynamic.npz``\ ・\ ``gap.dat``\ ・
``eigenvalue.dat``\ （``gap.dat``\ と\ ``eigenvalue.dat``\ の名前は
``[eliashberg] output_gap`` / ``output_eigenvalue``\ で上書きできます。3 つは
互いに異なるファイルでなければなりません）
-- を、その実行が解く単一の\ ``pairing_type``\ について書き出します。\ ``gap_dynamic.npz``
は、基本のキー集合（``gap``\ ・\ ``iomega``\ ・\ ``T``\ ・
``pairing_type``\ ・\ ``frequency``\ ・\ ``eigenvalue``\ ・
``axis_order``\ ・\ ``normalization``\ ・\ ``momentum_convention``\ ・
``gap_sector_weights``\ ・\ ``gap_sector_labels``\ ・
``sector_selection``\ ・\ ``eigenvalue_selection``\ 。これらは返された
ギャップの運動量・振動数
パリティセクター4つの重み、その名前、その実行が選んだセクター
（``"channel"``\ ・\ ``"combined_parity"``\ ・\ ``"none"``\ 。べき乗反復が
射影したセクター。固有値ソルバーモードでは、計算した状態にチャネルに属する
ものがあれば\ ``"channel"``\ 、なければ\ ``"none"``\ ）、
および報告される主固有値を生んだ選択基準
（``"LR_projected"``\ ＝保存されたチャネルセクターに制限した対称性整合な解
（``num_eigenvalues``\ 非依存の基準）、``"LM"``\ ＝素の\ ``arnoldi``\ の絶対値
最大、``"LR"``\ ＝シフト付き Arnoldi 法による実部最大、
``"LR_retry"``\ ＝非射影の\ ``"LM"``\ 集合に正のチャネル固有値が無かったとき、
またはそのチャネルの主固有値の実部が集合の絶対値の最小値を下回った（チャネルの
実部最大を保証できなかった）ときの、実部最大を求める自動再求解、``"dense-LR"``\ ＝微小演算子の稠密な実部最大解、
``"shift-invert"``\ ＝シードで追跡したブランチ、``"iteration"``\ 、``"not-converged"``\ ＝保証された主固有値が無く
値は\ ``NaN``\ ）です。
:ref:`動的ソルバーのペアリングチャネル <sc_dynamic_channels>`\ を参照）に
加えて、\ ``bond_channels``\ （``true``\ ）、\ ``bond_delta_r`` /
``bond_reverse``\ （アーカイブのボンドトポロジー。上記の
``longitudinal_bond_delta_r`` / ``longitudinal_bond_reverse``\ に
対応）、\ ``bond_archive``\ （解決されたアーカイブのパス）、
``bond_residency``\ （``"device"``\ ・\ ``"host"``\ ・\ ``"stream"``\ の
いずれか。カーネルが選んだメモリ配置）、\ ``bond_parity_leakage``
（実測されたパリティ交換の漏れ。\ ``[eliashberg]
parity_leakage_tol``\ を参照）、\ ``gap_bond_projection``\ （各ボンド
形状因子へ射影したギャップ。複素\ ``ndarray(B, norb, norb, Nmat)``\ 。
``gap_bond_projection[m, a, b]``\ は、軌道\ ``a``\ が原点のセルに、軌道\ ``b``\ が
:math:`+R_m`\ のセル（``R_m = delta_r[m]``\ ）にある対の実空間ギャップ振幅
:math:`\Delta_{ab}(+R_m)`\ 、すなわち Transfer 行\ :math:`(+R_m, a, b)`\ のボンド上の
振幅で、\ :math:`\Delta_{ab}(\mathbf{k}) = \sum_R e^{+i\mathbf{k}\cdot R}
\Delta_{ab}(R)`\ とします）を追加で持ちます。\ ``matsubara_basis = "ir"``\ の場合はさらに
``matsubara_basis``\ ・\ ``ir_tol``\ ・\ ``ir_wmax``\ ・\ ``ir_L``\ ・
``bond_ir_fit_residual_rel``\ （ボンドバーテックスの成分ごとの IR
フィット残差。実数\ ``ndarray(B, B)``\ 。\ ``[eliashberg]
ir_fit_tol``\ を参照）を持ちます。\ ``eigenvalue.dat``\ には
``# bond_channels=true``\ ・\ ``# residency=<...>``\ 、計算された
場合は\ ``# parity_leakage=<...>``\ のヘッダー行が追加されます。
アーカイブの状態が静的 RPA 極を越えているときに限り、両ファイルに
``rpa_past_pole``\ 、\ ``rpa_pole_indicator_spin``\ / ``_charge``\ 、\ ``rpa_pole_q_spin``\ /
``_charge``\ （npz のキー、および\ ``eigenvalue.dat``\ の\ ``# key=value``\ ヘッダー行）も
加わります。値はアーカイブの dress した感受率から復元します（\ :ref:`bond_rpa_pole`\ ）。
サイト上の動的計算（\ ``bond_channels``\ なし、\ ``chi0q_mode = "flex"``\ ）も、極を越えると
同じ2つのファイルに同じキーを書きます。値は FLEX のアーカイブ\ ``chiq_s``\ / ``chiq_c``\ が
記録したもの、このチェック以前のアーカイブではアーカイブの dress した感受率から復元した
ものです。スピン軌道の動的計算は\ ``rpa_*_spinful``\ を書きます（\ ``eigenvalue.dat``\ では
``# key = value``\ 行）。

動的ソルバーの\ ``eigenvalue.dat``\ は、オンサイトのものも含めて
``# gap_sector_weights even_k_even_w=... odd_k_even_w=...
even_k_odd_w=... odd_k_odd_w=...``\ のヘッダー行（小数6桁）を
1行持ちます。これは npz の\ ``gap_sector_weights``\ キーと同じ4つの
数値です。その直後に
``# sector_selection=<channel|combined_parity|none>``\ の行、続いて
``# eigenvalue_selection: <LR_projected|LM|LR|LR_retry|dense-LR|shift-invert|iteration|not-converged>``\ の行が
続きます。シード付きの shift-invert 実行（\ ``seed_eigenvector``\ と\ ``eigenvalue_method =
"shift-invert-*"``\ 。シードが重なりで報告する固有対を選びます）では、注記が
``eigenvalue.dat``\ のコメント行として書かれ、同じ文が npz のキー
``eigenvalue_seed_branch``\ にも書かれます。その内容は、値がシードで追跡した
ブランチであり、実部最大とは限らないことです（\ :ref:`sc_seed_eigenvector`\ ）。
どちらも、有限のチャネル一致の主固有値を報告したときにだけ書かれ、ほかの実行では
書かれません。固有値表の\ ``match(1=channel even-frequency sector)``\ 列では、
指定チャネルの偶振動数セクターの重みが全体の半分を超える固有対に
``1``\ が付きます（\ :ref:`sc_dynamic_channels`\ ）。条件を満たす固有対がない場合
（\ ``sector_selection``\ が\ ``none``\ ）は、列見出しは従来の\ ``match(1=channel-parity)``\ の
ままで、値はすべて\ ``0``\ です。

**インプロセスの経路** （``[mode.param]
longitudinal_bond_pairing``\ ）。リクエストされたチャネル
（``singlet``\ ・\ ``triplet``\ のいずれか、または両方）ごとに、
設定リファレンスの\ ``[file.output]``\ 名の下に3つのファイルを
書き出します（デフォルトは\ ``eliashberg_bond_<type>.npz``\ ・
``gap_bond_<type>.dat``\ ・\ ``eigenvalue_bond_<type>.dat``\ ）。
これらは全ての FLEX 出力ファイルの **後** に書き出されるため、
対形成ステップの失敗が FLEX の結果を損なうことはありません。

- ``eliashberg_bond_<type>.npz``\ は、上記の\ ``gap_dynamic.npz``
  と同じキー集合（``gap_bond_projection``\ 、IR の場合は
  ``bond_ir_fit_residual_rel``\ を含む）を、\ ``bond_archive``
  （バーテックスは FLEX の計算自身の配列から構築され、ファイルでは
  ありません）を除いて持ち、さらに\ ``eigenvalues_all``\ （固有値
  ソルバーが返す全スペクトル。取得できた場合）、\ ``scf_converged``
  と\ ``scf_iterations``\ （FLEX の計算自身の収束状態）、
  ``state``\ （FLEX の計算が収束していれば\ ``"last_map_chi /
  final_green"``\ 、していなければ\ ``"mixed: last-map chi, final
  green"``\ ）を持ちます。対形成ステップは FLEX の計算が収束
  しなくても実行されます（コストはすでに払われているため）。この
  ラベルは\ ``scf_converged = false``\ とともに、結果が自己無撞着な
  対形成固有値ではなく SCF の軌跡上の診断値であることを示します。
  すべての動的ギャップアーカイブと同様に\ ``eigen_converged``\ も持ちます。
  チャネルの固有値が定まらなかったときは\ ``False``\ で、\ ``eigenvalue``\ は
  ``NaN``\ です。原因は、求解の失敗（べき乗反復\ ``solver_mode = "iteration"``
  の場合、\ ``gap``\ はチャネルの固有ベクトルであるとは確認されていません）か、計算した状態のどれもチャネルに属さないこと
  （\ :ref:`sc_dynamic_channels`\ を参照）のどちらかです。
- ``gap_bond_<type>.dat``\ は\ ``gap.dat``\ と同じ単一周波数の
  テキストスライスです。
- ``eigenvalue_bond_<type>.dat``\ は\ ``eigenvalue.dat``\ と同じ
  形式で、\ ``# eigen_converged=<true|false>``\ ・\ ``# bond_channels=true``\ ・
  ``# scf_converged=<true|false>``\ ・\ ``# state=<...>``\ ・
  ``# residency=<...>``\ 、計算された場合は\ ``#
  parity_leakage=<...>``\ 、および上記の\ ``# gap_sector_weights ...``
  と\ ``# sector_selection=...``\ のヘッダー行を持ちます。最終 FLEX マップが静的 RPA 極を
  越えたときは、\ ``eliashberg_bond_<type>.npz``\ とこのヘッダーに\ ``rpa_past_pole``\ 、
  ``rpa_pole_indicator_<channel>``\ 、\ ``rpa_pole_q_<channel>``\ も加わります
  （\ :ref:`bond_rpa_pole`\ ）。
  ``# eigen_converged=<true|false>``\ は\ ``=``\ の前後に空白がなく、静的な
  ``eigenvalue.dat``\ では\ ``# eigen_converged = true``\ と書かれるため、パイプラインは
  空白に寛容な方法（\ ``eigen_converged``\ の後の文字列から\ ``=``\ と空白を取り除く）
  で判定してください。

失敗したチャネル（メモリの拒否、条件数または IR フィットの拒否、
固有値ソルバーの失敗、書き出しの失敗のいずれか）は3つのファイルの
いずれも書き出しません。失敗はログに記録され、（あれば）次に
リクエストされたチャネルの計算は続行されます。


データ読み込みの例
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

以下にデータの読み込み方の例を示します。

.. code-block:: python

    import numpy as np
    data = np.load('output/chiq.npz')

    chiq = data['chiq']
    freq_index = data['freq_index']

    # ゼロ振動数の位置（出力に含まれない場合は IndexError）
    static = np.flatnonzero(freq_index == data['nmat'] // 2)[0]
    chiq_static = chiq[static]
