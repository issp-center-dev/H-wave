.. _Ch:Troubleshooting:

トラブルシューティング: エラーと警告のメッセージ
================================================

この付録は、H-wave のメッセージを、それが現れる場面ごとにまとめ、原因と対処を示す。すべてのメッセージの一覧ではない。プログラムには数千のメッセージがあり、その多くは、ファイル名、キー、期待される値をメッセージ自身が述べている。ここに挙げるのは、通常の入力の誤りで現れるものと、本文だけでは対処が分かりにくいものである。

メッセージを探すときは、その文面のうち変わらない部分でこのページを検索する。実行ごとに変わる部分（ファイル名や値）は *斜体* で書いてある。

.. _troubleshooting_reading:

失敗の現れ方
------------

H-wave は、問題を次の 3 つの形のどれかで知らせる。

- ``ERROR`` **のログ行。** 次の形の行が出て、

  ::

     2027-01-01 10:58:48,790 ERROR qlms: [mode.param] CellShape must be given for UHFk.

  プログラムは終了ステータス 1 で終わる。コロンの前の名前（\ ``qlms``\ 、\ ``qlms.uhfk``\ 、\ ``qlms.read_input``\ 、\ ``qlms.wan90`` など）は、問題を見つけたプログラムの部分を表す。下の項目に断りがない限り、結果のファイルは書かれない。

- **Python のトレースバック。** 最後の行がメッセージである。たとえば

  ::

     ValueError: CoulombIntra in ./coulombintra.dat declares R=(0, 0, 1) orbitals (1, 1) = (8+0j): the documented operator is on-site and same-orbital (R = 0, a == b); off-site or inter-orbital entries belong in CoulombInter

  それより上の行は、検査がプログラムのどこにあるかを示すもので、入力を直すためには読まなくてよい。終了ステータスは 1 である。

- ``WARNING`` **のログ行。** 計算は続き、終了ステータスは変わらない。警告は、プログラムが
  無視したもの、置き換えたもの、確かめられなかったものを述べている。したがって、結果が
  意図したものでない可能性がある。

これらはすべて、通常の実行の ``INFO`` の行と同じく、標準エラー出力に書かれる。

見落としやすい点が 2 つある。

- **終了ステータス 0 は、反復が収束したことを意味しない。** UHFr、UHFk、FLEX は、自己無撞着の
  反復が ``EPS`` に達しないまま ``IterationMax`` で止まったときにも、結果を書く。実行のたびに
  ``scf_status.dat`` （\ ``converged = true`` または ``false``\ ）を確かめること。
  :ref:`troubleshooting_convergence` を参照。

- **その計算で使われなかったキーは、実行の最後に報告される。** ソルバーのキーではあるが、
  選んだ設定では使われないものについての警告で、結果を書いた後に出る。正常に終わった実行でも、
  ログの最後の数行を読むこと。知られていないキーがあれば、プログラムは最初に止まる。

.. _troubleshooting_toml:

パラメータファイル
------------------

これらは、相互作用のファイルを読む前に出るメッセージである。どのプログラムが出すかは、
**プログラム** の行に示す。\ ``hwave_check`` を使うと、計算をせずに確認できる（\ :ref:`check_input`\ ）。

- ``tomli._parser.TOMLDecodeError:`` *description* ``(at line`` *L*\ ``, column`` *C*\ ``)``

  **原因 :** パラメータファイルが、示された行と桁で TOML として正しくない。たとえば、値のないキー、引用符のない文字列、同じキーやテーブルの重複。

  **対処 :** その行を直す。文字列には引用符が要る（\ ``mode = "UHFk"``\ ）。真偽値は小文字の ``true`` と ``false`` である。

  **プログラム :** hwave, hwave_sc, hwave_tsweep, hwave_dos [エラー]

- ``mode is not defined in [mode]. The values are UHFr, UHFk, RPA, FLEX.``

  **原因 :** ``[mode]`` セクションか、その ``mode`` キーがない。

  **対処 :** ``mode`` に ``"UHFr"``\ 、\ ``"UHFk"``\ 、\ ``"RPA"``\ 、\ ``"FLEX"`` のいずれかを指定する。

  **プログラム :** hwave [エラー]

- ``mode is incorrect: mode=``\ *mode*\ ``. Write it as '``\ *name*\ ``'.``

  ``mode is incorrect: mode=``\ *mode*\ ``. The values are UHFr, UHFk, RPA, FLEX.``

  **原因 :** ``mode`` が ``UHFr``\ 、\ ``UHFk``\ 、\ ``RPA``\ 、\ ``FLEX`` のどれでもない。セクションやキーの名前と違い、この値は大文字と小文字が区別される。

  **対処 :** 綴りを直す。

  **プログラム :** hwave [エラー]

- ``[``\ *table*\ ``] unknown key '``\ *key*\ ``'. Did you mean '``\ *name*\ ``'?``

  ``top level: unknown section '``\ *name*\ ``'.``

  **原因 :** この名前のセクションやキーは H-wave にない。大文字と小文字の違いは問題にならない。似た名前があれば、それが示される。名前がセクションの中にないときは、このメッセージと以下のメッセージは、テーブル名の代わりに ``top level:`` で始まる。

  **対処 :** 綴りを直すか、キーを削除する。自分用のメモには、\ ``[x-notes]`` のように名前が ``x-`` で始まる最上位のセクションを使う。H-wave はこれを読まない。

  **プログラム :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [エラー]

- ``[``\ *table*\ ``] '``\ *key*\ ``' is not read here; write it as '``\ *name*\ ``' in [``\ *other table*\ ``].``

  ``[``\ *table*\ ``] '``\ *key*\ ``' is not read here; write it as the section [``\ *section*\ ``].``

  ``[mode.param] 'param': [mode.param] has no nested param table.``

  **原因 :** キーやセクションが誤ったテーブルにある。たとえば、\ ``calc_scheme`` は ``[mode]`` に、\ ``Nmat`` は ``[mode.param]`` に書く。

  **対処 :** メッセージのとおりに移す。

  **プログラム :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [エラー]

- ``[``\ *table*\ ``]`` *name* ``is given more than once with different spellings (``\ *spellings*\ ``); the case of a name does not matter.``

  ``[``\ *table*\ ``]`` *name* ``is given more than once with different spellings (``\ *spellings*\ ``); keys are case-insensitive.``

  **原因 :** セクションとキーは大文字と小文字を区別せずに読まれる。一つのテーブルに、同じ名前が ``CoulombIntra`` と ``coulombintra`` のように 2 回書かれている。2 番目の形は、ソルバーのクラスを Python から直接使ったときに出る。

  **対処 :** どちらか一方だけを残す。

  **プログラム :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [エラー]

- ``[``\ *table*\ ``]`` *name* ``must be a table, got`` *value*\ ``.``

  **原因 :** ``file = "a.toml"`` のように、セクションの名前に値が与えられている。

  **対処 :** ``[file]`` のようにセクションとして書き、その下にキーを書く。

  **プログラム :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [エラー]

- ``[file.input.interaction] '``\ *key*\ ``' is not a key of`` *mode or program*\ ``. Write '``\ *name*\ ``'.``

  **原因 :** もう一方の入力形式のキーが書かれている。UHFr は実空間のファイル（\ ``Trans``\ 、\ ``InterAll`` など）を、ほかのソルバーは Wannier90 形式のファイル（\ ``Geometry``\ 、\ ``Transfer`` など）を読む。2 番目の文は、このソルバーの形式に対応するキーがあるときに出る。

  **対処 :** このソルバーのキーを、その形式のファイルとともに使う。

  **プログラム :** hwave, hwave_sc, hwave_tsweep, hwave_dos, python -m hwave.initial [エラー]

- ``[``\ *table*\ ``]`` *key* ``must be`` *what is expected*\ ``, got`` *value*\ ``.``

  ``[``\ *table*\ ``]`` *key* ``must be`` *what is expected*\ ``, got`` *value*\ ``. Remove the quotes.``

  **原因 :** 値の型が違う（数や真偽値を引用符で囲んだ、整数が必要なところに小数を書いたなど）、そのキーが受け付ける語でない、または範囲の外にある。\ ``hwave`` （選んだモードについて）と ``hwave_sc`` は、ファイルを読む前に、すべての値をキーの一覧と照合し、見つかった問題をまとめて報告する。その計算で使われない値も対象になる。FLEX は、\ ``longitudinal_bond_pairing`` が ``"none"`` でないときに ``[eliashberg]`` も検査する。\ ``hwave_tsweep`` は、\ ``[continuation]`` を検査し、FLEX の値と、\ ``hwave_sc`` を実行するときはその値も、すべての温度について最初の計算の前に検査する。この場合、ファイルは何も書かれない。整数は ``8.0`` と書いてもよい。

  以下の節には、同じ値についてソルバーのクラスが出すメッセージも載せてある。それらは、クラスを Python から直接使ったときや、ほかのプログラムが使ったときに出る。

  **対処 :** 値を直す。数と真偽値は引用符なしで書く。

  **プログラム :** hwave, hwave_sc, hwave_tsweep [エラー]

- ``[``\ *table*\ ``]`` *key* ``must be given for`` *mode or program*\ ``.``

  ``[file.input.interaction] Transfer must be given for`` *mode* ``(or the one-body terms as [file.input] trans_mod).``

  **原因 :** その計算に欠かせないキーがない。

  **対処 :** キーを加える。モードのパラメータファイルの節を参照。

  **プログラム :** hwave, hwave_sc, hwave_tsweep [エラー]

- ``[``\ *table*\ ``] '``\ *key*\ ``' has no effect in`` *mode*\ ``.``

  **原因 :** 正しいキーだが、ほかのソルバーだけが読む。この警告は計算の最初に出る。

  **対処 :** 一つのファイルを複数のソルバーで使っているなら、そのままでよい。そうでなければ、キーを削除するか、そのキーを読むソルバーを選ぶ。

  **プログラム :** hwave [警告]

- ``[mode.param] key(s) not read by this`` *mode* ``run:`` *keys*\ ``. They only apply to other settings of the solver.``

  **原因 :** 示されたキーはこのソルバーのものだが、この計算では使われなかった（たとえば別の ``calc_scheme`` のキー）。この警告は結果を書いた後に出る。

  **対処 :** ソルバーのパラメータの一覧で、それぞれのキーの説明を確かめる。この計算に使うつもりのないキーなら、そのままでよい。

  **プログラム :** hwave [警告]

- ``Unknown keyword`` *key*

  **原因 :** Python のクラス ``hwave.qlmsio.read_input_k.QLMSkInput`` を、知らない相互作用のキーで直接呼び出した（続いて ``Invalid input.`` が出る）。コマンドラインのプログラムは、そのようなキーを上のメッセージのいずれかで先に拒否する。

  **対処 :** キーを直す。各モードが読むキーは、そのモードのパラメータファイルの節を参照。

  **プログラム :** Python から呼び出した QLMSkInput [エラー]

- ``[file.output]`` *key* ``must be a file name (a string), got`` *value*\ ``.``

  ``[file.output] values must be file names (strings); got`` *key = value*

  **原因 :** ``[file.output]`` の出力ファイル名が文字列でない（たとえば ``energy = 3`` や ``green = true``\ ）。その実行が書かないファイルの名前も含めて、すべての名前を検査する。

  **対処 :** 名前を引用符で囲む。出力をやめるには、そのキーを書かない。

  **プログラム :** UHFr, UHFk, RPA, FLEX, hwave_sc, hwave_tsweep [エラー]

- ``[``\ *table*\ ``]`` *key* ``(``\ *name*\ ``) is the same file as [``\ *table*\ ``]`` *key* ``(``\ *name*\ ``), so one would overwrite the other; choose different names.``

  ``the outputs`` *A* ``(``\ *path*\ ``) and`` *B* ``(``\ *path*\ ``) resolve to the same file, so one would overwrite the other;`` *remedy*

  **原因 :** その実行の 2 つの出力が、同じファイルに書かれることになる。たとえば、UHFk の ``eigen`` と ``green`` に同じ名前を指定した場合（どちらにも拡張子 ``.npz`` が付く）。

  **対処 :** 2 つの出力に別の名前を付ける。

  **プログラム :** UHFr, UHFk, RPA, FLEX, hwave_sc, hwave_tsweep [エラー]

- ``[file.output] scf_status must be a file name (a string), or "" to disable the file; got`` *value*

  ``[file.output] scf_status =`` *name* ``is the same file as the output of`` *label* ``(``\ *path*\ ``); choose another name, or "" to disable the status file``

  **原因 :** 収束の記録のファイル名が文字列でないか、同じ実行の別の出力と同じ名前である。

  **対処 :** 別の名前にするか、キーを省いて ``scf_status.dat`` を使うか、\ ``scf_status = ""`` として記録を書かないようにする。

  **プログラム :** UHFr, UHFk, RPA, FLEX [エラー]

- ``[mode] flag_fock must be a boolean (true or false), got`` *value*\ ``.``

  ``Parameter '``\ *name*\ ``' should be boolean, not string. Use '``\ *name* ``= true' instead of '``\ *name* ``= "``\ *value*\ ``"'``

  ``Parameter '``\ *name*\ ``' has invalid value '``\ *value*\ ``'. Expected boolean (true/false).``

  **原因 :** ``flag_fock`` が真偽値でない（たとえば文字列である）。UHFk では、\ ``"true"`` と ``"false"`` （\ ``yes`` / ``no``\ 、\ ``on`` / ``off``\ 、\ ``1`` / ``0`` も）は 2 つ目のメッセージ（警告）を出して受け入れられる。それ以外の文字列では実行が止まる。UHFr は文字列を受け付けない。

  **対処 :** 真偽値を引用符なしで書く: ``flag_fock = true``\ 。

  **プログラム :** UHFr, UHFk [エラーまたは警告]

.. _troubleshooting_uhf_param:

電子数、スピン、温度（UHFr、UHFk）
----------------------------------

*緩和可* と書いた検査は、\ ``[mode.param]`` に ``trustme_interaction_range = true`` を指定すると警告になる。そのとき実行の最初に ``TRUST-ME mode enabled. parameter checks are relaxed`` が出る。それ以外の検査は、どの場合にも実行を止める。

- ``[mode.param] none of Ncond, Nelec and filling is specified.``

  ``[mode.param] both Ncond (or Nelec) and filling are specified; give one of them.``

  ``Neigher Ncond nor filling is specified.``

  ``Both Ncond and filling are specified.``

  **原因 :** 電子数の指定は、\ ``Ncond`` （\ ``Nelec`` も同じキーとして読まれる）か ``filling`` のどちらか一方だけで行う。\ ``Ncond = 0`` は指定なしとして扱われる。（3 つ目のメッセージは、この綴りのまま表示される。）

  **対処 :** ``Ncond`` か ``filling`` の一方だけを指定する。電子のない系は ``filling = 0`` と書く。

  **プログラム :** UHFr, UHFk [エラー]

- ``Both Ncond and Nelec are specified: Ncond used``

  **原因 :** ``Nelec`` は ``Ncond`` の別名である。両方があるときは ``Ncond`` の値が使われる。

  **対処 :** どちらかを消す。

  **プログラム :** UHFr, UHFk [警告]

- ``[mode.param] filling must be >= 0.0 and <= 1.0, got`` *value*\ ``.``

  ``Parameter range check failed for filling``

  **原因 :** ``filling`` が 0 から 1 の範囲にない。\ ``filling`` は、電子数を 1 粒子状態の数（軌道とサイトごとに 2）で割ったものなので、ハーフフィリングは ``0.5`` である。

  **対処 :** 0 から 1 の値を指定する。

  **プログラム :** UHFr, UHFk [エラー]

- ``value not integer``

  ``round_to_int: unknown mode`` *mode*

  **原因 :** ``filling`` を指定したとき、電子数 ``filling`` ×（状態の数）が整数にならない。既定の ``Ncond_round_mode = "strict"`` では実行が止まる。\ ``"exact"`` では警告を出して丸める。2 つ目のメッセージは、\ ``Ncond_round_mode`` が ``as-is``\ 、\ ``strict``\ 、\ ``exact``\ 、\ ``round``\ 、\ ``round-up``\ 、\ ``round-down``\ 、\ ``round-to-zero``\ 、\ ``round-off`` のどれでもないことを表す。（RPA と FLEX で同じメッセージが出る場合は :ref:`troubleshooting_rpa` を参照。）

  **対処 :** その格子で整数になる ``filling`` を選ぶか、\ ``Ncond`` で指定するか、丸めを行う ``Ncond_round_mode`` を選ぶ。

  **プログラム :** UHFr, UHFk [エラーまたは警告]

- ``Ncond must satisfy 0 <= Ncond <= Nstate (``\ *Nstate*\ ``): Ncond=``\ *Ncond*

  **原因 :** 電子数が負であるか、1 粒子状態の数 *Nstate* （2 × サイト数 × 軌道数。UHFk では ``CellShape`` のサイト）を超えている。\ *緩和可。* ただし ``hwave`` は、負の値に対しては緩和していても ``[mode.param] Ncond must be >= 0, got`` *value*\ ``.`` を出して止まる。

  **対処 :** ``Ncond`` を直す。格子の大きさのほうが誤っている場合はそちらを直す。

  **プログラム :** UHFr, UHFk [エラー]

- ``Ncond must be an integer at T = 0: Ncond=``\ *Ncond*\ ``. Set T > 0, or, with filling, a rounding Ncond_round_mode such as "round"``

  **原因 :** ``T = 0`` では整数個の状態を占有するが、電子数が整数でない（\ ``Ncond`` で与えたか、\ ``filling`` と ``Ncond_round_mode = "as-is"`` で与えた）。

  **対処 :** 電子数を整数にするか、\ ``T`` を 0 より大きくする（このとき ``2Sz`` は固定できない）。

  **プログラム :** UHFr, UHFk [エラー]

- ``Ncond must be an integer when 2Sz is fixed: Ncond=``\ *Ncond*\ ``, 2Sz=``\ *2Sz*

  **原因 :** ``2Sz`` を固定すると電子を 2 つのスピンに分けるので、電子の総数が整数でなければならない。

  **対処 :** 電子数を整数にするか、\ ``2Sz`` を省く（または ``2Sz = "free"`` とする）。

  **プログラム :** UHFr, UHFk [エラー]

- ``[mode.param] 2Sz must be an integer or 'free', got`` *value*\ ``.``

  ``mode.param.2Sz must be an integer or "free": 2Sz=``\ *value*

  **原因 :** ``2Sz`` が整数でない、数でない、または有限でない。このキーは全 :math:`S_z` の 2 倍である。不対電子 1 個は ``2Sz = 1`` になる。

  **対処 :** 整数か ``"free"`` を指定する。

  **プログラム :** UHFr, UHFk [エラー]

- ``[mode.param] 2Sz must be even(odd) when Ncond is even(odd): Ncond=``\ *Ncond*\ ``, 2Sz=``\ *2Sz*\ ``.``

  ``mode.param.2Sz must be even(odd) when Ncond is even(odd).``

  ``mode.param.2Sz must be even(odd) when Ncond is even(odd): 2Sz=``\ *2Sz*\ ``, Ncond=``\ *Ncond* ``(from filling)``

  **原因 :** ``2Sz`` と電子数の偶奇が合わないので、上向きと下向きの電子数に分けられない。2 つ目のメッセージの後に ``Parameter check failed for param_mod.`` が続く。\ *緩和可。*

  **対処 :** ``2Sz`` か電子数を 1 だけ変える。

  **プログラム :** UHFr, UHFk [エラー]

- ``2Sz must satisfy |2Sz| <= min(Ncond, Nstate - Ncond) (``\ *max*\ ``): 2Sz=``\ *2Sz*\ ``, Ncond=``\ *Ncond*\ ``, Nstate=``\ *Nstate*

  **原因 :** 与えられた ``Ncond`` と ``2Sz`` では、一方のスピンの電子数が 0 より小さいか、そのスピンの状態の数を超える。\ *緩和可。*

  **対処 :** ``2Sz`` の絶対値を小さくする。

  **プログラム :** UHFr, UHFk [エラー]

- ``[mode.param]`` *key* ``must be >=`` *limit*\ ``, got`` *value*\ ``.``

  ``[mode.param] Mix must be >= 0.0 and <= 1.0, got`` *value*\ ``.``

  ``mode.param.``\ *key* ``must be greater than`` *value*\ ``.``

  ``mode.param.``\ *key* ``must be smaller than`` *value*\ ``.``

  ``Parameter range check failed for param_mod.``

  **原因 :** パラメータが範囲の外にある。\ ``hwave`` は 1 つ目または 2 つ目のメッセージを出して止まる。ソルバーのクラスを直接使ったときと、検査を緩和したときは、\ ``must be greater than`` と ``must be smaller than`` の行が警告として出て、キーを示す。緩和していなければ、続く最後の行で実行が止まる。範囲は ``T`` ≥ 0、\ ``IterationMax`` ≥ 0、\ ``EPS`` ≥ 0、0 ≤ ``Mix`` ≤ 1 である。UHFr ではさらに ``Nsite`` ≥ 1 が要る（最後の行は ``parameter range check failed.``\ ）。\ ``Nsite`` を除いて *緩和可。*

  **対処 :** メッセージに示されたキーの値を直す。

  **プログラム :** UHFr, UHFk [エラー]

- ``EPS =`` *value* ``gives no usable convergence threshold 10^(-EPS) (it must be finite and greater than 0)``

  **原因 :** ``EPS`` はしきい値の指数で、残差が :math:`10^{-\mathrm{EPS}}` を下回ると反復が止まる。与えられた値が、数でない、有限でない、または :math:`10^{-\mathrm{EPS}}` が倍精度で 0 になるほど大きい。

  **対処 :** 指数を指定する。たとえば :math:`10^{-8}` なら ``EPS = 8``\ 。

  **プログラム :** UHFr, UHFk [エラー]

- ``2Sz-fixed mode is incompatible with spin-flip one-body terms: Sz is not conserved, so a fixed 2Sz is ill-defined. Use the Sz-free mode (omit 2Sz) for such systems.``

  ``2Sz-fixed mode is not supported with enable_spin_orbital; omit 2Sz (Sz-free mode).``

  ``2Sz-fixed mode found a spin-mixed block coexisting with pure-spin blocks; the per-group electron counts would double-count (sum != Ncond). Use the Sz-free mode (global chemical potential) for such systems.``

  **原因 :** ``2Sz`` を固定しているが、ハミルトニアンが :math:`S_z` を保存しない。1 体項にスピン間の項があるか、\ ``enable_spin_orbital = true`` が指定されている。

  **対処 :** ``2Sz`` を省く。

  **プログラム :** UHFk [エラー]

- ``2Sz-fixed mode: the interaction term(s)`` *terms* ``do not conserve S_z and are ignored under a fixed 2Sz (the spin-block structure removes every spin-off-diagonal element they contribute). Omit 2Sz (or set 2Sz = "free") to include them.``

  **原因 :** ``2Sz`` を固定すると、示された相互作用（\ ``PairLift``\ ）は平均場ハミルトニアンのスピン間の要素にしか寄与せず、その要素は取り除かれる。計算は、その項がないものとして続く。

  **対処 :** その項を効かせるなら、\ ``2Sz`` を省く（または ``2Sz = "free"`` とする）。

  **プログラム :** UHFk [警告]

- ``2Sz-fixed mode: cross-spin one-body entries up to`` *value* ``(``\ *ratio* ``relative to the transfer scale) are below the noise threshold (1e-8) and are ignored. If they are physical (e.g. weak spin-orbit coupling), use the Sz-free mode.``

  **原因 :** 1 体項に、スピン間のごく小さい項がある。\ ``2Sz`` を固定しているので、それらは落とされる。

  **対処 :** その項が意図したものなら、\ ``2Sz`` を省く。

  **プログラム :** UHFk [警告]

- ``gpu=true is not supported by the UHF solvers and is ignored; GPU execution is available for RPA, FLEX, and the dynamic Eliashberg solver.``

  **原因 :** ``gpu = true`` は UHFr と UHFk では効果がない。計算は CPU で行われる。

  **プログラム :** UHFr, UHFk [警告]

.. _troubleshooting_lattice:

格子（UHFk、RPA、FLEX）
-----------------------

- ``[mode.param] CellShape must be given for`` *mode*\ ``.``

  ``CellShape is missing. abort``

  ``Lattice initialization failed: 'CellShape' not found.``

  **原因 :** ``[mode.param]`` に ``CellShape`` がない。

  **対処 :** 3 つの格子ベクトルの方向の単位胞の数を指定する。たとえば ``CellShape = [4, 4, 1]``\ 。

  **プログラム :** UHFk; RPA, FLEX [エラー]

- ``[mode.param] SubShape is not compatible with CellShape:`` *SubShape* ``does not divide`` *CellShape*\ ``.``

  ``SubShape is not compatible with CellShape. abort``

  ``SubShape is not compatible with CellShape.``

  **原因 :** ``SubShape`` の成分が、対応する ``CellShape`` の成分を割り切らない。

  **対処 :** 各成分が ``CellShape`` の成分を割り切る ``SubShape`` を選ぶ（\ ``[4, 4, 1]`` に対して ``[2, 2, 1]`` など）。

  **プログラム :** UHFk; RPA, FLEX [エラー]

- ``[mode.param] CellShape must be >= 1, got`` *value*\ ``.`` （初めの 3 つのメッセージは ``SubShape`` についても出る）

  ``[mode.param] CellShape must have three entries in UHFk, got`` *value*\ ``.``

  ``[mode.param] CellShape must have one, two or three entries, got`` *value*\ ``.``

  ``[mode.param] SubShape =`` *SubShape* ``and CellShape =`` *CellShape* ``must have the same number of entries.``

  ``dimension of CellShape must be one, two, or three.``

  ``invalid CellShape.``

  ``dimension of SubShape does not match with that of CellShape.``

  ``invalid SubShape.``

  **原因 :** ``CellShape`` または ``SubShape`` が、1 個から 3 個の正の整数のリストでないか、2 つのリストの長さが違う。

  **対処 :** 両方を、同じ長さの正の整数のリストとして書く。UHFk では、どちらも 3 個の整数が要る。

  **プログラム :** UHFk, RPA, FLEX [エラー]

.. _troubleshooting_files:

相互作用と構造のファイル
------------------------

UHFr（.def ファイル）
^^^^^^^^^^^^^^^^^^^^^

- ``read_input: file not found:`` *file*

  **原因 :** ``[file.input]`` または ``[file.input.interaction]`` に指定したファイルを開けない。パスは、\ ``[file.input]`` の ``path_to_input`` に名前を続けたものである。

  **対処 :** 名前と ``path_to_input`` を確かめる。

  **プログラム :** UHFr [エラー]

- ``incorrect number of lines in`` *file*\ ``: expected=``\ *N*\ ``, found=``\ *M*

  ``incorrect number of lines in`` *file*\ ``: expected=``\ *N*\ ``, found=``\ *M*\ ``; the entries found are used``

  **原因 :** ファイルの 2 行目が *N* 個の項目を宣言しているが、ファイルには *M* 個ある（同じ添字の行は 1 個と数える）。相互作用のファイルでは実行が止まる。\ ``Initial`` と ``OneBodyG`` では 2 つ目のメッセージ（警告）になり、書かれている項目が使われる。

  **対処 :** 2 行目の数か、項目を直す。

  **プログラム :** UHFr [エラーまたは警告]

- ``duplicate items found in`` *file*

  **原因 :** 相互作用のファイルの 2 つの行が、同じ添字を持っている。

  **対処 :** 添字の組ごとに 1 行だけを残す。和を意図していたなら、値を手で足し合わせる。

  **プログラム :** UHFr [エラー]

- ``malformed line in`` *file*\ ``:`` *line*

  **原因 :** データの行（6 行目以降）の列の数が、最初のデータの行と違うか、少なすぎる。

  **対処 :** その行を直す。空行と ``#`` で始まる行は書いてよい。

  **プログラム :** UHFr [エラー]

- ``Transfer in`` *file* ``declares a non-finite coefficient at entry indices (i, s1, j, s2) =`` *indices*\ ``:`` *value*

  **原因 :** ``Trans`` のファイルの係数が ``nan`` または ``inf`` である。

  **対処 :** 値を直す。

  **プログラム :** UHFr [エラー]

- ``Range check failed for`` *type*

  ``Range check failed for Transfer``

  **原因 :** ファイルのサイトの添字が 0 ... ``Nsite`` − 1 の外にあるか、スピンの添字が 0 でも 1 でもない。サイトの添字は 0 から始まる。

  **対処 :** 添字か ``Nsite`` を直す。

  **プログラム :** UHFr [エラー]

- ``Hermite check failed for`` *type*

  **原因 :** ``Trans`` または ``InterAll`` の表が、\ ``hermite_tolerance`` （既定は :math:`10^{-8}`\ ）の範囲でエルミートでない。既定では警告で、与えられた表のまま計算が続く。\ ``strict_hermite = true`` では実行が止まる。

  **対処 :** すべての項について、両方向を複素共役の値で書く。この警告の後に得られた結果は使わないほうがよい。

  **プログラム :** UHFr [エラーまたは警告]

UHFk、RPA、FLEX（構造のファイルと Wannier90 形式のファイル）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``read_geom: file`` *file* ``not found``

  **原因 :** ``Geometry`` のファイルまたは相互作用のファイルを開けない（どちらの場合もメッセージは ``read_geom`` で始まる）。パスは、\ ``[file.input.interaction]`` の ``path_to_input`` に名前を続けたものである。

  **対処 :** 名前と ``path_to_input`` を確かめる。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- ``read_geom:`` *file*\ ``, line`` *n*\ ``: expected`` *what*\ ``, found`` *text*

  *file*\ ``: line 2 must be the number of orbitals (a positive integer), got`` *text*

  **原因 :** ``Geometry`` のファイル（1 つ目）または相互作用のファイルのヘッダ（2 つ目）が、示された行で期待される内容になっていない。

  **対処 :** ファイルを形式と見比べる。\ ``Geometry`` のファイルは、3 本の格子ベクトル、軌道の数、軌道ごとの位置からなる。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- *file*\ ``: line`` *n* ``has`` *m* ``columns, expected 7 (Rx Ry Rz a b Re Im)``

  *file*\ ``: line`` *n* ``has`` *m* ``columns, expected 7 (Rx Ry Rz a b Re Im); line 1 carries no '``\ *marker*\ ``' marker. Remove any extra tokens from a 7-column row, or, for a spin-resolved Transfer file, declare the format on line 1; an unmarked 9-column file is not guessed at.``

  **原因 :** 相互作用のファイルのデータの行が、形式の定める 7 列になっていない。スピンの添字を持つ ``Transfer`` のファイル（9 列）は、1 行目で形式を宣言しなければならない。

  **対処 :** その行を直す。9 列の ``Transfer`` のファイルであれば、メッセージに示された印を 1 行目に書く。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- *file*\ ``: this file declares the spin-resolved (9-column) Transfer format`` *format*\ ``, which is accepted only for the Transfer file (file.input.interaction.Transfer) of the hwave k-space input; it cannot be read here.``

  *file*\ ``: line`` *n*\ ``: orbital index`` *i* ``is outside 1..``\ *norb* ``(the norb of line 2; spin-resolved rows use physical orbital indices)``

  *file*\ ``: line`` *n*\ ``: spin index`` *s* ``is invalid, expected 0 (up) or 1 (down)``

  *file*\ ``: the spin-resolved Transfer format requires every degeneracy to be 1 (found`` *values*\ ``)``

  **原因 :** これらは 9 列の ``Transfer`` の形式（列は ``Rx Ry Rz a b s t Re Im``\ ）に関するものである。この形式は ``Transfer`` にだけ使える。軌道の添字はスピンを含まない軌道（1 ... 2 行目の norb）を指し、スピンの添字は 0 と 1 で、縮重度はすべて 1 でなければならない。

  **対処 :** メッセージのとおりにファイルを直す。ほかの相互作用のファイルは 7 列で書く。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- ``read_w90: degeneracy count mismatch in`` *file*\ ``: expected=``\ *N*\ ``, found=``\ *M*

  ``read_w90: more distinct R-points than declared (nr=``\ *N*\ ``) in`` *file*

  ``read_w90: non-unit degeneracies require a dense file listing all`` *N* ``R-points (found`` *M*\ ``) in`` *file*

  **原因 :** ファイルのヘッダ（3 行目の格子ベクトルの数と、それに続く縮重度）が本体と合わない。Wannier90 が書くファイルのように縮重度が 1 でないものを含む場合は、すべての格子ベクトルを並べなければならない。

  **対処 :** ヘッダを直す。手で書くファイルでは、3 行目に数えた格子ベクトルごとに縮重度 ``1`` を 1 個書く。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- ``read_w90: duplicate (``\ *indices*\ ``) entries found in`` *file*

  **原因 :** ファイルの 2 つの行が、同じ格子ベクトルと軌道の添字を持っている。

  **対処 :** 項目ごとに 1 行だけを残す。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- *type* ``in`` *file* ``declares a non-finite coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``):`` *value*

  **原因 :** ファイルの係数が ``nan`` または ``inf`` である。

  **対処 :** 値を直す。

  **プログラム :** UHFk, RPA, FLEX, hwave_sc [エラー]

- ``range check for`` *type* ``failed.``

  ``_check_cellsize failed. interaction range exceeds cell shape.``

  **原因 :** 示されたファイルの格子ベクトルが、ある方向で ``CellShape`` のセルの数を超える範囲に及んでいる。このとき、項とその周期的な像が同じサイトの対に重なる。\ *緩和可*: ``trustme_interaction_range = true`` では、ベクトルがセルの中に折り返され、同じベクトルに重なった項目は足し合わされる。

  **対処 :** ``CellShape`` を大きくする。折り返したハミルトニアンを意図しているなら ``trustme_interaction_range = true`` を指定する。

  **プログラム :** UHFk [エラー]

- ``orbital index check failed for`` *type*\ ``.``

  ``_check_orbital_index failed. invalid orbital index found in interaction definitions.``

  **原因 :** 示されたファイルの軌道の添字が、\ ``Geometry`` のファイルの軌道の数より大きい。軌道の添字は 1 から始まる。

  **対処 :** 添字を直すか、\ ``Geometry`` のファイルの軌道の数を直す。

  **プログラム :** UHFk [エラー]

- ``Hermiticity check failed: |T_ba(-r)^* - T_ab(r)| =`` *value*

  **原因 :** ``Transfer`` の表が、\ ``hermite_tolerance`` （既定は :math:`10^{-8}`\ ）の範囲でエルミートでない。ある項目 :math:`T_{ab}(R)` に、複素共役の値を持つ相手 :math:`T_{ba}(-R)` がない。既定では警告で、計算は続く。\ ``strict_hermite = true`` では、該当する項目を並べて実行が止まる。

  **対処 :** すべてのホッピングについて両方向を書く。\ ``strict_hermite = true`` で一度実行すると、該当する項目が分かる。この警告の後に得られた結果は使わないほうがよい。

  **プログラム :** UHFk [エラーまたは警告]

- *type* ``in`` *file* ``declares`` *entry* ``=`` *value* ``with NO partner entry at R=``\ *R* ``orbitals (``\ *b*\ ``,`` *a*\ ``): declare both directions (X_ab(R) = conj(X_ba(-R)))``

  *type* ``in`` *file* ``is not Hermitian-closed:`` *entry* ``=`` *value* ``but the partner entry R=``\ *R* ``orbitals (``\ *b*\ ``,`` *a*\ ``) =`` *value2* ``(expected conj =`` *value3*\ ``).``

  **原因 :** 2 体の相互作用のファイルに、項目 :math:`X_{ab}(R)` があるのに相手の :math:`X_{ba}(-R)` がないか、2 つの値が複素共役になっていない。2 つの項目は同じ結合を表す。

  **対処 :** 両方向を、対応する値で書く。異なる軌道の間のオンサイトの項では、(a, b) と (b, a) の両方を書くことになる。

  **プログラム :** UHFk, RPA, FLEX, hwave_sc [エラー]

- ``CoulombIntra in`` *file* ``declares`` *entry* ``=`` *value*\ ``: the documented operator is on-site and same-orbital (R = 0, a == b); off-site or inter-orbital entries belong in CoulombInter``

  ``CoulombInter in`` *file*\ ``: the on-site row of orbital`` *a* ``with itself (R = (0, 0, 0), value V =`` *V*\ ``) is the Hubbard term U = V plus a one-body level shift V/2``

  **原因 :** ``CoulombIntra`` には 1 つの軌道のハバード項（R = 0、a = b）だけを、\ ``CoulombInter`` には異なる軌道またはサイトの間の相互作用だけを書く。項目が誤ったファイルにある。

  **対処 :** その項目をもう一方のファイルに移す。2 つ目のメッセージは、オンサイトで同じ軌道の ``CoulombInter`` の行をどう書き直すか（\ ``CoulombIntra`` とオンサイトエネルギーのシフト）を説明している。

  **プログラム :** UHFk, RPA, FLEX, hwave_sc [エラー]

- *type* ``coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``) (1-based) in`` *file* ``is complex:`` *value*\ ``.``

  **原因 :** ``PairHop`` 以外の 2 体の係数に虚部がある。複素数にできるのは ``Transfer`` と ``PairHop`` だけである。丸め誤差の大きさの虚部は 0 として受け入れられる。

  **対処 :** 実数の係数を使う。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- ``Extern in`` *file* ``is not Hermitian: H_ab(R) =`` *value* ``at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``), but the partner H_ba(-R)``

  ``Extern in`` *file* ``has an entry whose magnitude overflows at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``):`` *value*

  **原因 :** 外場のファイルがエルミートでないか、表現できないほど大きい値を含む。

  **対処 :** すべての項目について両方向を書く。\ :math:`H_{ab}(R) = H_{ba}(-R)^*`\ 。

  **プログラム :** RPA, FLEX [エラー]

- *label* ``has`` *n* ``entries with orbital indices outside 1..``\ *norb* ``(1-based file indices; the spin-dependent rows of a spin-orbital-format file) but [mode] enable_spin_orbital is false. These terms are ignored.``

  *label* ``has`` *n* ``entries with orbital indices outside 1..``\ *norb* ``(1-based file indices). These terms are ignored.``

  **原因 :** 1 体のファイルに、軌道の添字が軌道の数を超える行がある。\ ``enable_spin_orbital = true`` 用に書かれたファイルでは、それは 2 つ目のスピンの行である。その設定がないと、これらの行は落とされ、残りの行で計算が続く。

  **対処 :** ファイルがスピン軌道の形式なら ``[mode]`` に ``enable_spin_orbital = true`` を指定する。そうでなければその行を消す。

  **プログラム :** UHFk, RPA, FLEX [警告]

- ``interaction table has orbital index`` *index* ``>= norb (``\ *norb*\ ``) at irvec=``\ *R*\ ``: two-body interaction tables use physical orbital indices in every mode, so this entry is invalid input (it is not a spin-dependent term that could be ignored).``

  **原因 :** 2 体の相互作用のファイルに、軌道の数を超える軌道の添字がある。2 体のファイルは、\ ``enable_spin_orbital = true`` のときにも、スピンを含まない軌道の添字を使う。

  **対処 :** 添字を直す。

  **プログラム :** UHFk, RPA, FLEX [エラー]

.. _troubleshooting_initial:

初期状態と再開のファイル（UHFr、UHFk）
--------------------------------------

- ``range check failed for Initial``

  ``hermite check failed for Initial``

  **原因 :** ``Initial`` のファイルに、0 ... ``Nsite`` − 1 の外のサイトの添字か、0 と 1 以外のスピンの添字がある。または、与えられたグリーン関数がエルミートでない。

  **対処 :** ファイルを直す。すべての要素 :math:`G_{i\sigma, j\tau}` について、要素 :math:`G_{j\tau, i\sigma}` が複素共役の値で書かれていなければならない。

  **プログラム :** UHFr [エラー]

- ``read_input_k: file`` *file* ``not found``

  ``read_input_k: file not found:`` *file*

  **原因 :** ``[file.input]`` に指定したファイル（\ ``initial``\ 、\ ``initial_uhf``\ 、\ ``geometry_uhf``\ 、\ ``onebodyg_uhf`` など）を開けない。UHFk は ``green`` に拡張子 ``.npz`` を付けて書く。\ ``green = "green"`` で書いたファイルは ``initial = "green.npz"`` として読む。

  **対処 :** 名前、拡張子、\ ``[file.input]`` の ``path_to_input`` を確かめる。

  **プログラム :** UHFk, RPA, FLEX [エラー]

- ``initial and initial_uhf can not be specified simultaneously.``

  **原因 :** ``[file.input]`` が、初期グリーン関数を 2 通りに指定している。

  **対処 :** ``initial`` （UHFk の ``green`` の出力）か ``initial_uhf`` （UHFr の形式のテキストファイル）の一方だけを残す。

  **プログラム :** UHFk [エラー]

- ``unknown initial_mode`` *value*\ ``: it must be one of "zero", "one", "unity", "random", "conventional_random"``

  **原因 :** ``[file.input]`` の ``initial_mode`` が、示された値のどれでもない。このキーは、\ ``initial`` も ``initial_uhf`` も指定されていないときにだけ読まれる。

  **対処 :** 示された値のどれかを使う。秩序状態から始めるには、その状態をファイルに書き（\ :ref:`initial_states` を参照）、\ ``initial`` に指定する。

  **プログラム :** UHFk [エラー]

- ``initial green function:`` *file*\ ``: expected an NPZ archive containing`` *names*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: shape`` *shape* ``does not match`` *expected*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: UHFk CellShape`` *shape* ``does not match`` *expected*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: UHFk SubShape`` *shape* ``does not match`` *expected*

  ``initial green function:`` *file*\ ``:`` *name*\ ``: UHFk enable_spin_orbital`` *flag* ``does not match`` *expected*

  **原因 :** ``initial`` のファイルが、この格子のグリーン関数ではない。\ ``green`` の配列がない（たとえば ``eigen`` のファイルである）か、別の ``CellShape``\ 、\ ``SubShape``\ 、軌道の数、\ ``enable_spin_orbital`` で書かれている。

  **対処 :** 同じ格子の設定の実行が書いた ``green`` の出力を指定するか、\ ``initial`` なしで始める。別の ``SubShape`` の状態をそのまま使うことはできない。

  **プログラム :** UHFk [エラー]

- ``initial_uhf requires SubShape = [1, 1, 1]; give a sublattice-ordered initial state through initial (green.npz) instead``

  ``initial green function in coord space requires geometry.dat``

  **原因 :** ``initial_uhf`` は副格子のないときにだけ読め、あわせて ``geometry_uhf`` が要る。

  **対処 :** ``geometry_uhf`` を指定する。副格子があるときは、初期状態を ``initial`` で与える。

  **プログラム :** UHFk [エラー]

- ``read_input_k:`` *file*\ ``: row`` *i s j t* ``appears twice with different values`` *v1* ``and`` *v2* ``(tolerance`` *tol*\ ``)``

  ``initial_uhf: rows (``\ *i s j t*\ ``) and (``\ *i' s j' t*\ ``) give the same element G[s=``\ *s*\ ``, a=``\ *a*\ ``; t=``\ *t*\ ``, b=``\ *b*\ ``](d=``\ *d*\ ``) with different values`` *v1* ``and`` *v2* ``(tolerance`` *tol*\ ``)``

  **原因 :** ``initial_uhf`` のファイルが、初期グリーン関数の 1 つの要素を 2 回、\ :math:`10^{-10}` を超えて違う値で与えている。同じ行が繰り返されているか、変位を ``CellShape`` を法として取ると 2 つの行が同じ軌道の対と同じ変位 *d* を表している。

  **対処 :** ``geometry_uhf`` と ``CellShape`` がファイルに合っているかを確かめ、その要素の値を 1 つにする。

  **プログラム :** UHFk [エラー]

.. _troubleshooting_convergence:

収束と結果（UHFr、UHFk）
------------------------

自己無撞着の反復が収束したかどうかは、出力ディレクトリの ``scf_status.dat`` に記録される（\ :ref:`UHFr <subsec:scf_status.dat>`\ 、\ :ref:`UHFk <subsec:scf_status_uhfk.dat>`\ ）。反復が収束してもしなくても、実行は終了ステータス 0 で正常に終わり、結果のファイルはすべて書かれる。FLEX については\ :ref:`troubleshooting_flex` を参照。

- ``UHFr calculation is failed: rest=``\ *residual*\ ``, eps=``\ *eps*\ ``.``

  ``UHFk calculation failed: rest=``\ *residual*\ ``, eps=``\ *eps*\ ``.``

  **原因 :** 反復が、残差が :math:`10^{-\mathrm{EPS}}` を上回ったまま ``IterationMax`` に達した。UHFr は 1 つ目のメッセージを警告として出す。UHFk は 2 つ目を ``INFO`` の行として出すだけである。\ ``scf_status.dat`` は ``converged = false`` になる。書かれたファイルは最後のステップのもので、解ではない。

  **対処 :** ``IterationMax`` を大きくする、\ ``Mix`` を小さくする、別の初期状態から始める（UHFk では、未収束の実行の ``green`` の出力を ``initial`` に指定して続けられる）。残差が減らずに振動するときは、まず ``Mix`` を小さくする。

  **プログラム :** UHFr; UHFk [警告]

- ``no SCF step was performed (IterationMax =`` *n*\ ``);`` *consequence*

  **原因 :** ``IterationMax`` が 0 なので、1 ステップも行われなかった。書かれるのは ``scf_status.dat`` だけである（\ ``converged = false``\ 、\ ``iterations = 0``\ ）。

  **対処 :** ``IterationMax`` を 1 以上にする。

  **プログラム :** UHFr, UHFk [警告]

- ``find mu: not converged. abort``

  **原因 :** ``T`` > 0 で、指定された電子数を与える化学ポテンシャルが見つからなかった。

  **対処 :** ``Ncond`` （または ``filling``\ ）と ``T`` を確かめる。ハミルトニアンに非常に大きい値や有限でない値があると探索が失敗することがあるので、相互作用のファイルも確かめる。

  **プログラム :** UHFr, UHFk [エラー]

- ``OneBodyG is required to output green function.``

  **原因 :** ``[file.output]`` に ``green`` があるのに、書き出す要素を並べた ``OneBodyG`` のファイルが ``[file.input]`` にない。メッセージのレベルは ``ERROR`` だが、実行は続き、ほかのファイルは書かれる。欠けるのはグリーン関数だけである。

  **対処 :** ``[file.input]`` に ``OneBodyG`` を指定する。

  **プログラム :** UHFr [エラー]

- ``_save_greenone: onebodyg_uhf and geometry_uhf are required``

  ``_save_greenone: one-body Green output (onebodyg) is not supported in spin-orbital mode``

  **原因 :** ``[file.output]`` に ``onebodyg`` （UHFr のテキスト形式のグリーン関数）があるのに、\ ``[file.input]`` に ``onebodyg_uhf`` と ``geometry_uhf`` の両方がないか、\ ``enable_spin_orbital = true`` が指定されている。メッセージのレベルは ``ERROR`` だが、実行は続く。このファイルだけが書かれない。

  **対処 :** 入力の 2 つのファイルを指定する（\ :ref:`onebodyg <uhfk-output-onebodyg>` を参照）。

  **プログラム :** UHFk [エラー]

- ``FATAL: Ne=``\ *Ne*\ ``. Ne should be even for calculating fij``

  ``FATAL: 2Sz=``\ *2Sz*\ ``. 2Sz should be even for calculating fij``

  ``NOT IMPLEMENTED: Sz even and Sz != 0: this case will be implemented in near future``

  **原因 :** ``[file.output]`` に ``fij`` があるが、これは電子数が偶数で、\ ``2Sz = 0`` または ``2Sz`` を固定しないときにだけ書かれる。\ ``FATAL`` とあるが警告であり、ほかのファイルは書かれる。欠けるのは ``fij`` だけである。

  **対処 :** ``[file.output]`` から ``fij`` を除くか、電子数と ``2Sz`` を変える。

  **プログラム :** UHFr [警告]

- ``export`` *type*\ ``: the vectors of the exported terms are wider than the`` *shape* ``enlarged cells. Set trustme_interaction_range = true to use`` *file* ``as input.``

  **原因 :** ``export_hamiltonian`` で書き出した相互作用のファイルが、副格子の格子のセルの数を超える範囲に及んでいる。そのため、範囲の検査を緩めない限り、読み直すときに拒否される。

  **対処 :** 書き出したファイルを読む実行で ``trustme_interaction_range = true`` を指定する。

  **プログラム :** UHFk [警告]

.. _troubleshooting_rpa:

RPA
----

FLEX も同じパラメータとファイルを読むので、この節のメッセージは FLEX の実行でも現れる。

パラメータ
^^^^^^^^^^

- ``none of mu, Ncond, nor filling is specified``

  ``both mu and Ncond or filling are specified``

  ``both Ncond and filling are specified``

  ``[mode.param] both Ncond (or Nelec) and filling are specified; give one of them.``

  **原因 :** 占有の指定は、\ ``mu``\ 、\ ``Ncond`` （または ``Nelec``\ ）、\ ``filling`` のどれか 1 つだけで行う。

  **対処 :** 3 つのキーのうち 1 つだけを残す。

  **プログラム :** RPA, FLEX [エラー]

- ``[mode.param] T must be given for`` *mode*\ ``.``

  ``[mode.param] T must be > 0, got`` *T*\ ``.``

  ``T must be greater than zero: T=``\ *T*

  **原因 :** ``T`` が 0、負、または指定されていない。RPA と FLEX は有限温度で計算する。

  **対処 :** ``[mode.param]`` で ``T`` を 0 より大きくする。

  **プログラム :** RPA, FLEX [エラー]

- ``value not integer``

  **原因 :** RPA と FLEX では、このメッセージは、ソルバーのクラスを Python から直接使い、\ ``filling`` を指定し、かつ ``T`` が 0 または指定されていないときにだけ出る。このとき、\ ``T`` 自体の検査より前に、電子数が絶対零度の場合と同じように丸められる。

  **対処 :** ``T`` を 0 より大きくする。

  **プログラム :** RPA, FLEX [エラー]

- ``Ncond must satisfy 0 < Ncond < Nstate (``\ *Nstate*\ ``): Ncond=``\ *Ncond*

  ``[mode.param] Ncond must be > 0, got`` *value*\ ``.``

  ``[mode.param] filling must be > 0.0 and < 1.0, got`` *value*\ ``.``

  **原因 :** バンドが空であるか、完全に詰まっている（\ ``filling = 0`` や ``1`` を含む）。化学ポテンシャルを探索するので、部分的に詰まったバンドが要る。\ *Nstate* は 2 ×（セルの数）×（軌道の数）である。

  **対処 :** ``Ncond`` または ``filling`` を直す。あるいは ``mu`` を直接指定する。

  **プログラム :** RPA, FLEX [エラー]

- ``Nmat must be even: Nmat=``\ *Nmat*

  ``[mode.param] Nmat must be >= 2, got`` *Nmat*\ ``.``

  ``Nmat must be greater than zero: Nmat=``\ *Nmat*

  **原因 :** 松原振動数の数 ``Nmat`` は、正の偶数でなければならない。

  **対処 :** ``Nmat`` を直す。

  **プログラム :** RPA, FLEX, hwave_sc, hwave_tsweep [エラー]

- ``[mode.param] SubShape is not set and defaults to CellShape =`` *shape*\ ``: the whole lattice is one supercell with`` *n* ``times the orbitals of the unit cell and 1 k point, and susceptibilities are written at q = 0 of that supercell only.``

  **原因 :** ``SubShape`` がないと、\ ``CellShape`` の全体が 1 つのセルとして扱われる。このとき感受率は 1 つの波数でしか得られず、計算は単位胞で行う場合よりずっと重い。

  **対処 :** スーパーセルを意図しているのでなければ、\ ``SubShape = [1, 1, 1]`` （要素の数は ``CellShape`` と同じ）を指定する。

  **プログラム :** RPA, FLEX [警告]

- ``calc_scheme must be specified for chi0q-only mode.``

  ``calc_type='ring+ladder' requires calc_scheme='general' or 'auto'.``

  ``[mode] calc_type must be one of 'ring', 'ring+ladder', got`` *value*\ ``.``

  ``calc_type must be 'ring' or 'ring+ladder', got '``\ *value*\ ``'``

  **原因 :** 1 つ目のメッセージは、2 体の相互作用のファイルがなく、既約感受率だけを計算するときに出る。既定の ``calc_scheme = "auto"`` には、選ぶための材料がない。ほかは ``calc_type`` の値に関するものである。

  **対処 :** 相互作用なしの実行では、\ ``[mode]`` に ``calc_scheme = "reduced"`` または ``"general"`` を指定する。

  **プログラム :** RPA [エラー]

- ``calc_scheme='``\ *scheme*\ ``' solves with the density-diagonal part of the interaction, and the particle-hole vertex of`` *types* ``has no density-diagonal content: the interaction would have exactly zero effect (not an approximation). Use calc_scheme='general', which carries the full vertex.``

  **原因 :** ``calc_scheme = "reduced"`` が、それでは表せない ``Exchange`` または ``PairHop`` とともに指定されている。

  **対処 :** ``calc_scheme = "general"`` または ``"auto"`` を使う（\ :ref:`calc_scheme の説明 <rpa_calc_scheme_auto>` を参照）。

  **プログラム :** RPA, FLEX [エラー]

- ``calc_scheme='auto' resolved to '``\ *scheme*\ ``' (``\ *reason*\ ``); H-wave 1.0.x resolved this input to '``\ *old*\ ``'.``

  **原因 :** ``calc_scheme = "auto"`` が、バージョン 1.0 では ``reduced`` で計算していた入力に ``general`` を選んだ。感受率は 4 軸ではなく 6 軸で書かれ、メモリと時間はそれに応じて増える（メッセージに見積もりがある）。

  **対処 :** ``chiq`` を読むスクリプトを 6 軸の配列に合わせる。または、1.0 の挙動を保つために ``calc_scheme = "reduced"`` を明示する。ただし、そのような入力に対しては近似になる（\ :ref:`migration_v2_rpa_auto` を参照）。

  **プログラム :** RPA, FLEX [警告]

- ``matsubara_frequency =`` *value* ``is outside the range 0 ..`` *max* ``(Nmat =`` *Nmat*\ ``)``

  ``matsubara_frequency =`` *value* ``is too long: a list is [index], [min, max] or [min, max, step].``

  ``matsubara_frequency =`` *value* ``is wrong: the step must not be zero.``

  ``matsubara_frequency =`` *value*\ ``: a list is [index], [min, max] or [min, max, step]``

  ``matsubara_frequency =`` *value* ``selects no frequency``

  ``invalid value for matsubara_frequency``

  **原因 :** ``matsubara_frequency`` は、\ ``chi0q`` と ``chiq`` に書く振動数を選ぶ。値は ``"all"``\ 、\ ``"center"`` （RPA の既定。\ ``"zero"`` も同じ意味）、\ ``"none"``\ 、1 個の添字、または 1 個から 3 個の整数のリストで、添字はすべて 0 ... ``Nmat`` − 1 になければならない。FLEX はこのキーを使わないが、誤った値は FLEX でも拒否される。

  **対処 :** 値を直す。

  **プログラム :** RPA, FLEX [エラー]

- ``[mode.param]`` *keys*\ ``: FLEX-only key(s), ignored in mode '``\ *mode*\ ``'.``

  **原因 :** 示されたキーは FLEX でしか働かない。

  **対処 :** それらを消すか、\ ``mode = "FLEX"`` で実行する。

  **プログラム :** RPA [警告]

- ``[mode.param] coeff_tail must be a real number, got`` *value*

  ``[mode.param] spinful_vertex_exchange must be a boolean, got`` *value*

  *key* ``=`` *value* ``is not a recognized boolean; use true/false (or yes/no, on/off, 0/1).``

  **原因 :** ``[mode.param]`` または ``[mode]`` のキーの値の型が違う。

  **対処 :** 数と真偽値は引用符なしで書く。

  **プログラム :** RPA, FLEX [エラー]

- ``HWAVE_RPA_THREADS must be an integer (0 or unset: automatic, 1: serial); got`` *value*

  **原因 :** 環境変数 ``HWAVE_RPA_THREADS`` に、整数でないものが設定されている。

  **対処 :** 設定を外すか、整数を設定する。

  **プログラム :** RPA, FLEX [エラー]

相互作用の入力
^^^^^^^^^^^^^^

- ``Coulomb cannot be specified together with CoulombIntra or CoulombInter``

  **原因 :** ``[file.input.interaction]`` に、\ ``Coulomb`` が ``CoulombIntra`` または ``CoulombInter`` とともに指定されている。\ ``Coulomb`` はその両方を含む。

  **対処 :** ``Coulomb`` だけを使うか、2 つの別々のファイルを使う。

  **プログラム :** RPA, FLEX [エラー]

- ``Transfer not found``

  **原因 :** ``[file.input.interaction]`` に ``Transfer`` がない。\ ``hwave`` が先へ進むのは、1 体部分が ``trans_mod`` で、または RPA で感受率が ``chi0q_init`` で与えられているときだけである。それ以外では、これより前に ``Transfer must be given`` を出して止まる。これらを与えずにソルバーのクラスを Python から直接使うと、この後 Python のエラー（\ ``AttributeError``\ ）になる。

  **対処 :** ``trans_mod`` や ``chi0q_init`` を使うつもりでなければ、\ ``Transfer`` を指定する。

  **プログラム :** RPA, FLEX [警告]

- ``PairHop declares`` *n* ``off-site term(s) (irvec != (0,0,0), or between orbitals of different sites per orbital_site) that this solver discards: only the on-site part of PairHop is represented``

  **原因 :** ``PairHop`` のオフサイトの項目は使われない。計算はオンサイトの項目だけで続く。

  **対処 :** 意図したものでなければ、オフサイトの項目を消す。それらを取り入れる設定はない。

  **プログラム :** RPA, FLEX [警告]

- *key* ``has`` *n* ``entries but the model has`` *m* ``orbitals (one label per orbital of the original cell``\ *note*\ ``)``

  *key* ``must hold non-negative integers, got`` *value*

  **原因 :** ``[mode.param]`` の ``orbital_site`` は、\ ``Geometry`` のファイルの軌道ごとに 1 個の非負の整数（サイトのラベル）を並べたリストでなければならない。

  **対処 :** リストを直す。

  **プログラム :** RPA, FLEX [エラー]

- *solver*\ ``: the R = 0 inter-orbital rows of`` *types* ``are treated as interactions between orbitals of the same site (Kanamori form, with their exchange crossing). If some of these orbitals sit on different sites of the cell, declare [mode.param] orbital_site (one site label per orbital) so that those rows are treated like off-site rows; declare all orbitals on one site to silence this message.``

  **原因 :** 単位胞に複数の軌道があり、そのうちの 2 つの間に R = 0 の相互作用があるが、\ ``orbital_site`` が指定されていない。プログラムは、すべての軌道が 1 つのサイトにあると仮定する。複数の原子を含むセルでは、この仮定で結果が変わる。

  **対処 :** ``orbital_site`` を指定する。同じ原子の軌道には同じラベルを、別の原子には別のラベルを付ける。

  **プログラム :** RPA, FLEX [警告]

- ``calc_type='ring+ladder' cannot represent an R = 0 interaction between orbitals of different sites ([mode.param] orbital_site):`` *type* ``declares`` *n* ``such row(s), e.g.`` *row*\ ``.``

  ``calc_type='ring+ladder' does not support off-site cross-spin/spin-flip two-body interactions``

  **原因 :** ``calc_type = "ring+ladder"`` は、横（スピン反転）のチャネルをオンサイトの相互作用だけで扱う。

  **対処 :** ``calc_type = "ring"`` を使うか、適用できる場合は ``transverse_bond_channels = true`` を使う（\ :ref:`Ch:Config_rpa` を参照）。

  **プログラム :** RPA [エラー]

- ``spin-orbital mode requires an even Geometry norb (the spin-orbital count = 2 * physical orbitals); got`` *n* ``in`` *file*

  *detail*\ ``; in spin-orbital mode the norb of the geometry file (the spin-orbital count, 2 x physical) must cover every 1-based Transfer index``

  **原因 :** ``enable_spin_orbital = true`` では、\ ``Geometry`` のファイルはスピン軌道（軌道の数の 2 倍）を並べ、\ ``Transfer`` はその添字を使う。バージョン 1.0 の ``Geometry`` のファイルで軌道の数が偶数のものは、ここでは検出されない。半分の数の軌道として読まれる（\ :ref:`migration_v2_so` を参照）。

  **対処 :** ``Geometry`` のファイルを、スピン軌道ごとに 1 行として書く。

  **プログラム :** RPA, FLEX [エラー]

- *file*\ ``: the spin-resolved Transfer format (``\ *format*\ ``) carries its own spin columns and physical orbital indices, which contradicts [mode] enable_spin_orbital = true (interleaved spin-orbital indices, Geometry norb = 2 * physical). Use one or the other.``

  *file*\ ``: line 2 of this spin-resolved Transfer file (``\ *format*\ ``) gives norb =`` *n*\ ``, but the Geometry norb is`` *m* ``(``\ *note*\ ``).``

  *file*\ ``: the spin-resolved Transfer declares`` *entry* ``=`` *value* ``with NO partner entry at`` *partner*\ ``: declare both directions (T_as,bt(R) = conj T_bt,as(-R))``

  **原因 :** 9 列の ``Transfer`` のファイルが、入力のほかの部分と整合しない。\ ``enable_spin_orbital = true`` と併用されている、軌道の数（2 行目）が ``Geometry`` のファイルと違う、または項目にエルミートな相手がない。

  **対処 :** 9 列のファイルか ``enable_spin_orbital = true`` のどちらか一方を使う。9 列のファイルの 2 行目は、スピンを含まない軌道の数である。

  **プログラム :** RPA, FLEX, UHFk [エラー]

- ``Extern file '``\ *file*\ ``': orbital index`` *i* ``is outside 1..``\ *n*\ ``.`` *note*

  ``Extern file '``\ *file*\ ``': its header declares`` *d* ``orbitals, but norb_phys =`` *n*\ ``.`` *note*

  ``[mode.param] coeff_extern must be a finite real number, got`` *value*

  ``coeff_extern is non-finite:`` *value*

  **原因 :** ``Extern`` のファイルは、どのモードでも（\ ``enable_spin_orbital = true`` でも）スピンを含まない軌道の添字（1 ... 軌道の数）を使う。または ``coeff_extern`` が有限の数でない。ファイルは ``coeff_extern`` が 0 のときにも検査される。

  **対処 :** ファイルまたは係数を直す。

  **プログラム :** RPA, FLEX [エラー]

別の実行から再利用するファイル
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``[file.input]`` の ``chi0q_init``\ 、\ ``trans_mod``\ 、\ ``green_init`` は、以前の実行が書いたファイルを読む。ファイルにはそれがどう書かれたかが記録されていて、実行は、自分の設定に合わないファイルを拒否する。一般的な対処は、今のバージョンと同じ格子でファイルを書き直すか、キーを消してその量を実行の中で計算させることである。

- ``read_chi0q failed:`` *detail*

  ``read_``\ *name* ``failed:`` *detail*

  **原因 :** ファイルを開けないか、期待される配列を持つアーカイブではない。名前は ``[file.input]`` の ``path_to_input`` に続けられる。H-wave が書くファイルの名前は ``.npz`` で終わる。

  **対処 :** 拡張子を含めて、名前を確かめる。

  **プログラム :** RPA, FLEX [エラー]

- ``chi0q from`` *file*\ ``: lattice volume (shape`` *shape*\ ``)``

  ``chi0q from`` *file*\ ``: unexpected shape for general scheme:`` *shape*\ ``.``

  ``chi0q from`` *file*\ ``: unexpected shape for reduced scheme:`` *shape*

  ``file '``\ *file*\ ``': wavevector_index row`` *n* ``is`` *found*\ ``, expected`` *expected* ``modulo the FFT grid`` *grid*\ ``. Regenerate the file on the current grid.``

  **原因 :** ``chi0q_init`` のファイルが、別の格子（\ ``CellShape``\ 、\ ``SubShape``\ ）、別の軌道の数、または別の ``calc_scheme`` （\ ``reduced`` は 4 軸、\ ``general`` は 6 軸）で計算されている。

  **対処 :** ファイルを書いた実行の設定を使うか、\ ``chi0q_init`` を消す。松原振動数の数は比較されないので、\ ``Nmat`` と ``T`` がファイルのものと同じであることを自分で確かめる。

  **プログラム :** RPA [エラー]

- ``file '``\ *file*\ ``' carries no momentum_convention marker and its content is not elementwise even under q -> -q``

  ``chi0q provenance from`` *file* ``records coeff_tail =`` *value* ``but no tail_endpoint marker``

  ``chi0q file '``\ *file*\ ``' lacks an 'index_convention' marker.``

  ``read_green:`` *file* ``has an ambiguous/old fold convention (no green_convention = "green_slot_first").``

  **原因 :** ファイルが、ある規約が変更または修正される前の、古いバージョンの H-wave で書かれている。内容を変換することはできない。

  **対処 :** 今のバージョンでファイルを計算し直す（\ :ref:`migration_v2` を参照）。

  **プログラム :** RPA, FLEX [エラー]

- ``chi0q_init file '``\ *file*\ ``' was produced with coeff_tail =`` *a* ``but the current config uses coeff_tail =`` *b*\ ``; the loaded chi0q keeps the file's tail treatment, which is NOT comparable with a recomputation under this config.``

  **原因 :** ファイルと実行とで ``coeff_tail`` が違う。ファイルはそのまま使われる。

  **対処 :** ``coeff_tail`` をファイルの値に合わせるか、計算し直す。

  **プログラム :** RPA [警告]

- ``chi0q from`` *file* ``records spin_orbital = False: it was produced by a non-spin-orbital run and cannot be used by a run with [mode] enable_spin_orbital = true.``

  ``chi0q from`` *file* ``carries no spin_resolved marker: it was not produced by a run on a spin-resolved (9-column) Transfer``

  ``chi0q from`` *file* ``records spin_resolved = True: it was produced by a run on a spin-resolved (9-column) Transfer and cannot be used by this run``

  **原因 :** ``chi0q_init`` のファイルと実行とで、1 体部分へのスピンの入り方（\ ``enable_spin_orbital``\ 、9 列の ``Transfer``\ 、どちらでもない）が違う。

  **対処 :** ``chi0q_init`` を消す。

  **プログラム :** RPA [エラー]

- ``chi0q_init file '``\ *file*\ ``' is a compact pair-space archive (chi_orbital_layout = 'pairs'), which RPA cannot read; write the full susceptibilities with [file.output] chi_full = true in the FLEX run that produced it``

  ``file '``\ *file*\ ``' holds sparse-IR node data (frequency_grid=sparse_ir_nodes); chi0q_init requires a uniform-grid file. Re-run FLEX with [mode.param] write_densified = true.``

  **原因 :** ファイルが、RPA では読めないコンパクト形式の FLEX の出力である。

  **対処 :** メッセージに示されたオプションを付けて、FLEX を実行し直す。

  **プログラム :** RPA [エラー]

- ``spin-diag transverse (ladder) channel cannot be combined with an externally supplied chi0q: the channel needs the Green's functions that produced this exact bubble. Recompute chi0q internally.``

  ``chi0q was supplied for a spin-diagonal band, and the product of the up and down Green's functions cannot be recovered from it: the spin-flip pair components of chiq are not computed and stay zero.``

  **原因 :** ``chi0q_init`` のファイルは、計算の横（スピン反転）の部分に必要なものを持っていない。1 つ目のメッセージでは実行が止まる（\ ``calc_type = "ring+ladder"``\ ）。2 つ目は警告で、このとき ``chiq`` のスピン反転の成分は 0 になる。

  **対処 :** ``chi0q_init`` を消す。

  **プログラム :** RPA [エラーまたは警告]

- *name* ``array shape`` *shape* ``does not match expected`` *expected*

  *file*\ ``: UHFk spin-orbital mode mismatch``

  **原因 :** UHFk の実行が書いた ``trans_mod`` または ``green_init`` のファイルが、別の ``CellShape``\ 、\ ``SubShape``\ 、軌道の数、\ ``enable_spin_orbital`` で書かれている。

  **対処 :** UHFk の実行と同じ格子の設定を使う。

  **プログラム :** RPA, FLEX [エラー]

計算の途中
^^^^^^^^^^

- ``RPA._find_mu: not converged. abort``

  **原因 :** 指定された占有を与える化学ポテンシャルが見つからなかった。

  **対処 :** ``Ncond`` または ``filling``\ 、\ ``T``\ 、1 体の入力を確かめる。\ ``mu`` を直接指定すれば、探索は行われない。

  **プログラム :** RPA, FLEX [エラー]

.. _troubleshooting_flex:

FLEX
----

:ref:`troubleshooting_rpa` のメッセージは FLEX にも当てはまる。\ ``hwave`` が計算の前に見つけた誤った値は、\ ``ERROR`` のログ行で報告される。その後に FLEX が入力を拒否するときは Python のトレースバックになるが、RPA と共通の検査の一部では ``ERROR`` のログ行になる。いずれも終了ステータスは 1 で、出力ファイルは書かれない。収束しなかった実行は拒否ではない。終了ステータス 0 で終わり、すべての出力ファイルを書く。ファイルが解でないことを示すのは、警告と ``scf_status.dat`` （\ :ref:`subsec:scf_status_flex.dat`\ ）だけである。

収束と解の質
^^^^^^^^^^^^

- ``FLEX did not converge after`` *n* ``iterations (diff=``\ *diff*\ ``, eps=``\ *eps*\ ``)``

  ``FLEX did not converge after`` *n* ``iterations (residuals sigma=``\ *a*\ ``, green=``\ *b*\ ``, component=``\ *c*\ ``, eps=``\ *eps*\ ``)``

  **原因 :** 反復が、自己エネルギーの変化がしきい値を上回ったまま ``IterationMax`` に達した。出力ファイルには最後の反復の値が入る。\ ``scf_status.dat`` は ``converged = false`` になる。

  **対処 :** 次の順に試す。\ ``mixing_scheme = "anderson"``\ 。より小さい ``Mix``\ 。より高い温度または弱い相互作用で収束した実行の自己エネルギーからの開始（\ ``sigma_init``\ 、\ :ref:`flex_sigma_init` を参照）。それでも駄目なら ``IterationMax`` を大きくする。\ :ref:`flex_tips` と FAQ（\ :ref:`Ch:FAQ`\ ）を参照。

  **プログラム :** FLEX [警告]

- ``FLEX iteration`` *n* ``looks divergent: |dSigma|/|Sigma| =`` *value*

  **原因 :** ストーナー因子が 1 に達し、自己エネルギーが 3 回続けてその大きさの半分以上変化したか、変化が有限でない。反復は続くが、解から離れつつある。メッセージに、考えられる原因が並ぶ。

  **対処 :** ``sigma_init`` から始めるときの温度や相互作用の刻みを小さくする、\ ``Mix`` を小さくする、または ``sigma_init`` なしで始める（\ :ref:`flex_stoner_divergence` を参照）。

  **プログラム :** FLEX [警告]

- *where*\ ``: chemical-potential root not bracketed after expansion to [``\ *a*\ ``,`` *b*\ ``] (N-Ncond =`` *x*\ ``,`` *y*\ ``).``

  *where*\ ``: chemical-potential search refused.``

  ``The self-energy has diverged (the self-energy is not finite); this is not a problem of the filling or the temperature.``

  **原因 :** 反復の途中で、指定された占有を与える化学ポテンシャルがなくなった。続く文が理由を述べる。目標の占有がこの状態の数では実現できない、自己エネルギーが有限でなくなった、または（IR 基底で）\ ``ir_wmax`` がスペクトルを覆っていない。

  **対処 :** 自己エネルギーが発散した場合は、上の発散と同じように対処する。そうでなければ、\ ``Ncond`` または ``filling`` と ``ir_wmax`` を確かめる。

  **プログラム :** FLEX [エラー]

- ``FLEX: the final self-energy is not causal: the largest eigenvalue of (Sigma - Sigma^dag)/2i at positive Matsubara frequencies is`` *value* ``(max|Sigma| =`` *scale*\ ``), and it must not be positive.``

  **原因 :** 結果は因果律を破っており、残差がどれだけ小さくても物理的な解ではない。ファイルはすべて書かれる。

  **対処 :** そのファイルを使わない。より高い温度で因果律を満たした実行の自己エネルギーから始め（\ ``sigma_init``\ ）、温度を段階的に下げる。

  **プログラム :** FLEX [警告]

- *solver*\ ``: the static RPA denominator is past its pole in`` *channel*\ ``.``

  **原因 :** 最終的なグリーン関数で、示されたチャネルの静的な RPA 感受率が発散の点を越えている。その状態は、そのチャネルの秩序に対して不安定である。出力には ``rpa_past_pole = true`` が記録される。

  **対処 :** そのような実行の対形成の固有値を、\ :math:`T_c` や相境界の解析に使わない。相互作用を弱くするか、温度を上げる（\ :ref:`静的 RPA 極を越えた最終反復 <flex_onsite_rpa_pole>` と :ref:`bond_rpa_pole` を参照）。

  **プログラム :** FLEX, hwave_sc, hwave_tsweep [警告]

- ``FLEX iteration`` *n*\ ``: the self-energy settled while flex_stoner_cap was still scaling the interaction (multiplied by`` *factor*\ ``). This is not a solution of the model; the run stops and is reported as not converged.``

  **原因 :** ``flex_stoner_cap`` は、最大のストーナー因子が 1 以上になるたびに相互作用を弱める。それが続いている間に、反復が定常になった。

  **対処 :** ``flex_stoner_cap`` を 1 に近づける。1 に近い値でもこのメッセージが出るなら、このパラメータでは RPA の極より下に解がない可能性がある。

  **プログラム :** FLEX [警告]

- ``non-finite chemical potential at iteration`` *n*

  ``non-finite Green function at iteration`` *n*

  **原因 :** ``flex_hartree_fock = true`` の反復で、\ ``nan`` または ``inf`` が生じた。

  **対処 :** 発散として対処する。相互作用を弱くする、温度を上げる、\ ``Mix`` を小さくする。

  **プログラム :** FLEX [エラー]

- ``FLEX IterationMax=0: no SCF step performed; no result other than the convergence status is written.``

  **原因 :** ``IterationMax = 0`` である。書かれるのは ``scf_status.dat`` だけである。

  **対処 :** ``IterationMax`` を 1 以上にする。

  **プログラム :** FLEX [警告]

パラメータと適用範囲
^^^^^^^^^^^^^^^^^^^^

- ``FLEX requires calc_scheme='reduced' or 'general', got '``\ *value*\ ``'.``

  ``FLEX does not support calc_type='ring+ladder' (the transverse ladder channel); FLEX general is ring-only. Use the default calc_type='ring' with calc_scheme='general'.``

  ``[mode] calc_type must be 'ring', got`` *value*\ ``.``

  **原因 :** ``[mode]`` の ``calc_scheme`` または ``calc_type`` が、FLEX にない値になっている。

  **対処 :** ``calc_scheme`` は ``"auto"``\ 、\ ``"reduced"``\ 、\ ``"general"`` のどれかにし、\ ``calc_type`` は書かない。

  **プログラム :** FLEX [エラー]

- ``mixing_scheme must be 'linear' or 'anderson', got '``\ *value*\ ``'.``

  ``[mode.param] IterationMax must be an integer >= 0, got`` *value*

  ``[mode.param]`` *key* ``must be a boolean, got`` *value*

  ``[mode.param] flex_stoner_cap must be a number strictly between 0 and 1, got`` *value*

  **原因 :** ``[mode.param]`` のキーの値が、型が違うか、選択肢の外にある。

  **対処 :** 値を直す（\ :ref:`flex_params` を参照）。

  **プログラム :** FLEX [エラー]

- ``[mode.param]`` *keys* ``set but longitudinal_bond_channels is not true; these bond-only options are ignored (not parsed).``

  ``matsubara_frequency is restricted or reordered, but FLEX does not apply it to its outputs; the option is ignored.``

  **原因 :** この実行では効果のないキーがある。FLEX は ``matsubara_frequency`` を出力ファイルに適用しない。

  **対処 :** そのキーを消すか、それが属するオプションを有効にする。

  **プログラム :** FLEX [警告]

- ``calc_scheme='general' FLEX (v1) supports spin_mode='spin-free' only, got '``\ *mode*\ ``'.``

  ``calc_scheme='reduced' FLEX does not support spin_mode='spinful'; spin-free and spin-diag are supported.``

  **原因 :** 1 体部分がスピンに依存している。スピンに依存する ``Transfer``\ 、\ ``Extern`` の外場、または磁気的な UHFk の状態の ``trans_mod`` / ``green_init`` のファイルによる。

  **対処 :** 常磁性の 1 体部分を使う。スピンに依存するバンドは、スピン軌道の FLEX（\ :ref:`flex_spin_orbital`\ ）が、その条件のもとで扱う。

  **プログラム :** FLEX [エラー]

- ``FLEX calc_scheme='general' does not support an off-site '``\ *type*\ ``' entry``

  **原因 :** オフサイトの ``Exchange`` または ``PairHop`` の項目が宣言されている。オフサイトの ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising`` は受け入れられる（\ :ref:`flex_scope` を参照）。

  **対処 :** その項目を消すか、\ ``longitudinal_bond_channels = true`` を使う（\ :ref:`flex_bond_hf_tutorial` を参照）。

  **プログラム :** FLEX [エラー]

- ``[mode.param] Nmat must be a positive even integer when flex_hartree_fock or longitudinal_bond_channels is true``

  ``flex_hartree_fock / longitudinal_bond_channels require calc_scheme='general' (or 'auto' resolving to it), got`` *value*

  ``[mode.param] longitudinal_bond_channels=true in FLEX requires flex_hartree_fock=true``

  ``[mode.param] a sublattice (SubShape=``\ *shape*\ ``) is not supported with flex_hartree_fock / longitudinal_bond_channels; run with SubShape = [1, 1, 1] (as many entries as CellShape)``

  **原因 :** ``flex_hartree_fock`` または ``longitudinal_bond_channels`` の前提が満たされていない。

  **対処 :** メッセージに示された設定を変える（\ :ref:`flex_bond_hf_tutorial` を参照）。

  **プログラム :** FLEX [エラー]

- *solver* ``requires [mode.param] flex_hartree_fock = true: the spin-orbital FLEX takes its first order from the self-consistent Hartree-Fock of every interaction term.``

  ``[mode] enable_spin_orbital = true (FLEX) does not accept`` *key* ``in this version: the spin-orbital run starts from the bare Hartree-Fock state.``

  **原因 :** ``enable_spin_orbital = true`` の FLEX には ``flex_hartree_fock = true`` が要り、\ ``sigma_init``\ 、\ ``trans_mod``\ 、\ ``green_init`` は読めない。

  **対処 :** :ref:`flex_spin_orbital` と :ref:`migration_v2_limits` を参照。

  **プログラム :** FLEX [エラー]

- ``[mode.param] longitudinal_bond_pairing must be one of 'none', 'singlet', 'triplet', 'both' (case-insensitive), got`` *value*

  ``[mode.param] longitudinal_bond_pairing needs the bond gate (longitudinal_bond_channels = true)``

  ``[eliashberg] pairing_type is not used here: in-process pairing selects its channels with [mode.param] longitudinal_bond_pairing; remove [eliashberg] pairing_type.``

  **原因 :** これらは、FLEX の中で行う対形成の計算（\ :ref:`flex_bond_pairing_tutorial`\ ）に関するものである。

  **対処 :** メッセージのとおりにキーを直す。

  **プログラム :** FLEX [エラー]

- ``longitudinal_bond_pairing (``\ *channel*\ ``) failed in phase`` *phase*\ ``:`` *detail*

  ``longitudinal_bond_pairing (``\ *channel*\ ``): the eigen-solver did not converge; the eigenvalue is recorded as NaN with eigen_converged = false (the FLEX outputs are unaffected).``

  **原因 :** FLEX の反復の後の対形成の計算が失敗した。FLEX の出力には影響せず、終了ステータスは変わらない。1 つ目のメッセージの場合、示されたチャネルの対形成のファイルは書かれない。

  **対処 :** 1 つ目のメッセージが出たら、\ *detail* に示された原因を直して実行し直す。出力ディレクトリにこれらのチャネルの対形成のファイルがあれば、以前の実行のものである。2 つ目のメッセージが出たら、その固有値を使わない。出力には ``eigen_converged = false`` と記録されている。固有値ソルバーについては :ref:`troubleshooting_sc` を参照。

  **プログラム :** FLEX [エラーまたは警告]

再開のファイル
^^^^^^^^^^^^^^

- ``sigma_init was written on CellShape`` *a* ``but this run uses`` *b*\ ``; the k-point layout differs even if the total volume matches. Regenerate sigma_init at this CellShape.``

  ``sigma_init shape`` *a* ``does not match this run's`` *b* ``(nblock, Nmat, Nvol, nd, nd); warm-start requires the same k-mesh and Matsubara grid. Regenerate sigma_init at this Nmat/CellShape.``

  **原因 :** ``sigma_init`` のファイルが、別の ``CellShape``\ 、\ ``Nmat``\ 、または軌道の数で書かれている。温度は違ってよいが、格子と振動数の数は同じでなければならない。

  **対処 :** ファイルを書いた実行の ``CellShape`` と ``Nmat`` を使う。

  **プログラム :** FLEX [エラー]

- ``sigma_init file '``\ *file*\ ``' holds sparse-IR node data (frequency_grid=sparse_ir_nodes); an IR-native seed requires [mode.param] matsubara_basis = 'ir' in this run, or re-run the seeding FLEX with [mode.param] write_densified = true.``

  **原因 :** ファイルが、\ ``write_densified = true`` なしの IR 基底の実行で書かれていて、この実行は一様な松原の格子を使っている。

  **対処 :** 2 つの実行で同じ ``matsubara_basis`` を使うか、最初の実行を ``write_densified = true`` で書く。

  **プログラム :** FLEX [エラー]

- ``sigma_init '``\ *file*\ ``' carries sigma_convention=``\ *value*\ ``; a run with flex_hartree_fock=true accepts only a "split" archive.``

  ``sigma_init '``\ *file*\ ``' is a split self-energy archive and a mean field (trans_mod/green_init) is also given``

  **原因 :** ``flex_hartree_fock = true`` では、自己エネルギーは 2 つの部分（静的と動的）に分けて保存される。そのオプションなしの実行のファイルは変換が要る。変換したファイルは ``trans_mod`` と ``green_init`` の代わりになる。

  **対処 :** メッセージのとおりに ``hwave_sigma_split`` でファイルを変換し（\ :ref:`flex_bond_hf_tutorial` を参照）、\ ``trans_mod`` / ``green_init`` を消す。

  **プログラム :** FLEX [エラー]

メモリ、GPU、追加のパッケージ
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``[mode.param] longitudinal_bond_channels=true: the estimated peak host memory`` *x* ``GiB (frequency batch 1) = 1.25 * (persistent + max phase row) exceeds longitudinal_bond_memory_cap_gb =`` *cap* ``GiB``

  ``spin-orbital bond`` *solver* ``needs an estimated peak of`` *x* ``GiB in phase`` *phase*

  **原因 :** 大きな配列を確保する前に、実行は必要なメモリを見積もり、上限を超えるなら拒否する（1 つ目は既定で 8 GiB、2 つ目は利用できるメモリの 80 %）。メッセージに、大きい配列が並ぶ。

  **対処 :** k 点の数または ``Nmat`` を減らす。計算機にメモリがあるなら、\ ``longitudinal_bond_memory_cap_gb`` （\ ``[eliashberg]`` では ``bond_memory_cap_gb``\ ）を上げる。

  **プログラム :** FLEX, hwave_sc [エラー]

- ``gpu=true requested but CuPy is not installed; falling back to the numpy (CPU) backend.``

  ``gpu=true requested but no usable CUDA device was found (``\ *detail*\ ``); falling back to the numpy (CPU) backend.``

  ``gpu_required=true but CuPy is not installed.``

  ``gpu_required=true but no usable CUDA device was found (``\ *detail*\ ``). Check the driver/runtime, or unset gpu_required to allow the CPU fallback.``

  ``[mode.param] gpu_required has no effect without gpu = true: the run uses the CPU.``

  **原因 :** ``gpu = true`` が指定されたが、GPU を使えない。既定では警告を出して CPU で計算する。\ ``gpu_required = true`` では実行が止まる。最後のメッセージは RPA と FLEX の警告で、\ ``gpu_required = true`` なのに ``gpu = true`` でないときに出る。

  **対処 :** 計算機の CUDA のバージョンに合う CuPy をインストールするか、\ ``gpu = false`` で実行する。最後のメッセージに対しては、\ ``gpu = true`` を加えるか、\ ``gpu_required`` を外す。

  **プログラム :** RPA, FLEX, hwave_sc [エラーまたは警告]

- *what* ``requires an estimated`` *x* ``GB of GPU memory but only`` *y* ``GB of`` *z* ``GB is free; expect a CuPy OutOfMemoryError. Reduce Nmat / the k-mesh, or run with gpu=false.``

  **原因 :** GPU のメモリの見積もりが、空いている量を超えている。実行は続くが、おそらく CuPy のメモリ不足のエラーで失敗する。

  **対処 :** ``Nmat`` または k 点の数を減らすか、\ ``gpu = false`` で実行する。

  **プログラム :** RPA, FLEX, hwave_sc [警告]

- ``matsubara_basis='ir' requires the optional 'sparse-ir' package; install it with 'pip install -U "sparse-ir>=2.1.5" "pylibsparseir>=0.10"' (https://sparse-ir.readthedocs.io).``

  **原因 :** IR 基底には、H-wave と一緒には既定でインストールされないパッケージが要る。

  **対処 :** メッセージのコマンドでインストールする。

  **プログラム :** FLEX, hwave_sc [エラー]

- *key* ``=`` *value* ``must be a finite number larger than 0``

  ``IR coefficient tail of`` *object* ``is not decaying (ratio`` *r* ``> 10*ir_tol): the object exceeds the basis bandwidth -- raise [mode.param] ir_wmax or tighten [mode.param] ir_tol.``

  **原因 :** 1 つ目のメッセージは、\ ``ir_tol`` または ``ir_wmax`` の値を拒否する。2 つ目は実行中の警告で、IR 基底がその量に対して狭すぎるので、結果は正確でない。

  **対処 :** ``ir_wmax`` をスペクトルの幅より大きくする（\ :ref:`IR 基底上の Hartree-Fock <flex_hf_ir_tutorial>` を参照）。

  **プログラム :** FLEX, hwave_sc [エラーまたは警告]

.. _troubleshooting_bond:

ボンド分解のチャネル（RPA、FLEX、hwave_sc）
-------------------------------------------

これらのメッセージは、\ ``[mode.param]`` の ``longitudinal_bond_channels = true`` または\ ``transverse_bond_channels = true``\ 、および ``[eliashberg]`` の ``bond_channels = true`` で現れる。

- ``dress_bond: the`` *channel* ``RPA denominator is singular or nearly singular at the q-point index (``\ *i*\ ``,`` *j*\ ``,`` *k*\ ``)``

  ``dress_batch: the`` *channel* ``RPA denominator is singular or nearly singular at bosonic Matsubara index`` *n* ``(grid index l=``\ *l*\ ``) and q-point index (``\ *i*\ ``,`` *j*\ ``,`` *k*\ ``); the bond path has entered the instability region.``

  **原因 :** 示された波数で、示されたチャネル（スピンまたは電荷）の RPA の分母が 0 に近い。系は不安定点の上か、それを越えたところにあり、そこでの有効相互作用には意味がない。

  **対処 :** 相互作用を弱くするか、温度を上げる。FLEX では、\ ``flex_guard_policy = "warn"`` とすると反復が特異に近い点を通り抜けられるが、最終的な状態はやはり検査される（\ :ref:`flex_near_instability` を参照）。\ ``enable_spin_orbital = true`` のときは、ボンドのチャネルのこの検査は緩められない。

  **プログラム :** RPA, FLEX, hwave_sc [エラー]

- *where*\ ``: max_shells=``\ *n* ``requested but this would drop shell(s) carrying declared nonzero off-site content:`` *shells*

  ``so_bond_topology: max_shells=``\ *n* ``would drop bond shell(s) used by nonzero interaction records:`` *shells*\ ``. Use max_shells >=`` *m*\ ``, or remove those declarations.``

  **原因 :** シェルの打ち切り（\ ``longitudinal_bond_max_shells``\ 、\ ``transverse_bond_max_shells``\ 、または ``[eliashberg]`` の ``bond_max_shells``\ ）が、入力ファイルで 0 でない値で宣言された相互作用を落とすことになる。

  **対処 :** 打ち切りを大きくするか外す。または、相互作用のファイルからその項目を消す。

  **プログラム :** RPA, FLEX, hwave_sc [エラー]

- ``validate_topology_against_mesh: channels`` *a* ``(delta_r=``\ *ra*\ ``) and`` *b* ``(delta_r=``\ *rb*\ ``) collide on the mesh`` *mesh*

  **原因 :** 相互作用の 2 つのボンドが、周期境界のために、この格子では同じ変位になる。たとえば、\ ``CellShape`` が 2 の方向での +1 と −1。

  **対処 :** その方向の ``CellShape`` を大きくする。

  **プログラム :** RPA, FLEX, hwave_sc [エラー]

- ``[mode.param] longitudinal_bond_channels=true and transverse_bond_channels=true cannot be combined``

  ``[mode.param] longitudinal_bond_channels=true is not supported with a sublattice (SubShape other than [1, 1, 1])``

  ``[mode.param] transverse_bond_channels=true needs separate up and down bands, not mixed with each other (an Extern term, or a Transfer that differs between up and down spin)``

  **原因 :** RPA のボンド分解のチャネルの前提が満たされていない。縦のチャネルには ``calc_type = "ring"`` が、横のチャネルには ``calc_type = "ring+ladder"`` と 2 つのスピンで異なるバンドが要り、どちらも副格子とは併用できない。

  **対処 :** メッセージに示された設定を変える（\ :ref:`Ch:Config_rpa` を参照）。

  **プログラム :** RPA [エラー]

- *type* ``coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``) has an imaginary part (``\ *im*\ ``). In H-wave's declaration convention the entry and its partner (−R,b,a) multiply the same operator, so the imaginary part has no operator content``

  ``Exchange coefficient at R=``\ *R* ``orbitals (``\ *a*\ ``,`` *b*\ ``) has an imaginary part (``\ *im*\ ``).``

  **原因 :** ``enable_spin_orbital = true`` で、\ ``PairHop`` 以外の 2 体の係数に虚部がある。

  **対処 :** 虚部を取り除く。

  **プログラム :** RPA, FLEX, hwave_sc [エラー]

- ``'``\ *file*\ ``' is not a spin-orbital bond archive (bond_archive_schema`` *schema*\ ``, spin_orbital`` *flag*\ ``)``

  ``companion green file '``\ *green*\ ``' named by '``\ *archive*\ ``' is missing (keep the archive, its sidecars and the green file together, or re-run FLEX)``

  **原因 :** ``hwave_sc`` がスピン軌道の FLEX の実行から読むボンドのアーカイブが、別の種類のものである。または、それに属するファイル（グリーン関数と、アーカイブの横の ``.npy`` ファイル）がそろっていない。

  **対処 :** メッセージに示された設定の FLEX でアーカイブを書き、その実行の出力ディレクトリをそのまま保つ（\ :ref:`flex_so_bond_archive` を参照）。

  **プログラム :** hwave_sc [エラー]

- ``the Green function '``\ *file*\ ``' breaks S_z (leak = max off-sector |G| / max |G| =`` *x* ``> 1e-12) although this run's input conserves S_z; it was produced from a different Hamiltonian. Regenerate it from this run's input.``

  **原因 :** ``bond_green`` のファイルは 2 つのスピンを混ぜているが、この実行の入力は混ぜていない。

  **対処 :** この実行の相互作用のファイルでグリーン関数を書く（\ :ref:`sc_so_bond_green` を参照）。

  **プログラム :** hwave_sc [エラー]

- ``the static pair weight w = GG is NOT Hermitian (max |w - w^dag| =`` *x* ``> tol`` *tol*\ ``).``

  ``the static pair weight w = GG is NOT positive semi-definite (min eigenvalue =`` *x* ``< -tol`` *tol*\ ``).``

  **原因 :** ``bond_channels = true`` の静的なソルバーには、反転対称性と時間反転対称性を持つグリーン関数が要る。与えられたもの（\ ``bond_green``\ 、またはこの実行のバンド）にはそれがない。

  **対処 :** 対称なグリーン関数を与えるか、\ ``bond_channels = false`` とする（\ :ref:`sc_bond_channels_static` を参照）。

  **プログラム :** hwave_sc [エラー]

.. _troubleshooting_sc:

hwave_sc（エリアシュベルグ方程式）
----------------------------------

``hwave_sc`` は、最初にパラメータファイルのセクションとキーの名前、および値を検査し、見つかった問題をすべてログ行で報告する（\ ``hwave_sc: ...`` の形で、\ ``ERROR`` の語は付かない）。パラメータファイルが見つからないときと、ファイルの読み込みや ``chi0q_mode = "calc"`` の RPA の計算の検査で止まるときも、ログ行になる（\ ``hwave_sc: ...`` や ``qlms...: ...``\ ）。それより後で入力を拒否するときは、通常は Python のトレースバックになる。どちらも終了ステータスは 1 である。終了ステータス 3 には特別な意味がある。実行は最後まで進んでファイルを書いたが、固有値が得られなかった（下を参照）。相互作用のファイルについての :ref:`troubleshooting_files` のメッセージは、ここにも当てはまる。

設定
^^^^

- ``[eliashberg]`` *key* ``must be`` *what is expected*\ ``, got`` *value*\ ``.``

  ``[eliashberg]`` *key* ``must be one of`` *choices*\ ``, got`` *value*\ ``. Write it as`` *choice*\ ``.``

  ``[eliashberg] spectral_shift needs eigenvalue_method = "arnoldi" or solver_mode = "iteration"; the eigenvalue solver`` *method* ``does not use it. Remove spectral_shift, or change one of them.``

  ``[eliashberg] eigenvalue_method = "subspace" is not available with frequency = "dynamic"; use "arnoldi" or a shift-invert method.``

  ``Unknown pairing_type: '``\ *value*\ ``'. Use 'singlet' or 'triplet'.``

  ``Unknown eigenvalue method:`` *value*

  ``Unknown init_gap mode: '``\ *value*\ ``'. Available:`` *choices*

  **原因 :** ``[eliashberg]`` のキーの値が、型が違う（たとえば引用符つきの ``max_iter = "50"`` や ``num_eigenvalues = 4.5``\ ）か、範囲または選択肢の外にある。または、2 つの値の組み合わせが正しくない。\ ``solver_mode``\ 、\ ``pairing_type``\ 、\ ``eigenvalue_method`` の語は小文字で書く。大文字も受け付けるのは、スピン軌道モードでない、ボンドを分解した動的ソルバーだけである。\ ``Unknown`` で始まるメッセージは、ソルバーの関数を Python から呼び出したときにだけ出る。

  **対処 :** 値を直す。

  **プログラム :** hwave_sc [エラー]

- ``[eliashberg] gpu_required has no effect without gpu = true: the run uses the CPU.``

  **原因 :** ``gpu_required`` は、\ ``gpu = true`` を満たせないときの動作を決めるだけのキーである。

  **対処 :** GPU を使うなら ``gpu = true`` とする。使わないなら ``gpu_required`` を削除する。

  **プログラム :** hwave_sc [警告]

- ``[mode.param] SubShape (sublattice folding) is not supported by the Eliashberg module: fold the model into the unit cell yourself, or set SubShape = [1, 1, 1] explicitly.``

  ``[mode.param] filling must be specified.``

  ``[mode.param] filling must be specified. Ncond not yet supported in eliashberg. Use filling.``

  **原因 :** ``hwave_sc`` には、明示的に書いた ``SubShape = [1, 1, 1]`` （\ ``SubShape`` を省くと ``CellShape`` 全体を意味する）と、\ ``filling`` による占有の指定が要る。

  **対処 :** ``[mode.param]`` に ``SubShape = [1, 1, 1]`` と ``filling`` を書く。\ ``Ncond`` があれば、等価な ``filling`` に置き換える。両方を書いたファイルは RPA と FLEX が拒否する。

  **プログラム :** hwave_sc [エラー]

- ``eliashberg.frequency='dynamic' requires chi0q_mode='flex' (full-frequency chiq_s/chiq_c and a dressed green are only produced by the FLEX path); got chi0q_mode='``\ *value*\ ``'``

  **原因 :** 振動数に依存するソルバーは、FLEX の実行の出力を読む。

  **対処 :** ``chi0q_mode = "flex"`` とし、FLEX の実行と同じ ``Nmat`` を使う（\ :ref:`sc_dynamic_frequency` を参照）。

  **プログラム :** hwave_sc [エラー]

- *prefix*\ ``: [eliashberg] pairing_type =`` *value* ``has no meaning in spin-orbital mode: the gap is one general 2N x 2N spin-orbital matrix, not a singlet or a triplet channel. Remove pairing_type.``

  *prefix*\ ``: an off-site row (R =`` *R*\ ``, orbitals`` *ab*\ ``) in`` *type* ``needs [eliashberg] bond_channels = true``

  **原因 :** ``enable_spin_orbital = true`` では、\ ``hwave_sc`` の一部のキーと入力が使えない。

  **対処 :** :ref:`sc_spin_orbital` の、拒否される組み合わせの一覧を参照。

  **プログラム :** hwave_sc [エラー]

- *type*\ ``: an off-site`` *kind* ``row (R =`` *R*\ ``, orbitals`` *ab*\ ``, value`` *v*\ ``) has no density part, so the q-only pairing vertex of bond_channels = false cannot represent it (it would contribute nothing).``

  **原因 :** オフサイトの ``Exchange`` または ``PairHop`` の行が宣言されているが、既定の対形成の頂点ではそれを表せない。

  **対処 :** ``[eliashberg]`` に ``bond_channels = true`` を指定するか、その行を消す（\ :ref:`sc_supported_inter` を参照）。

  **プログラム :** hwave_sc [エラー]

- *file*\ ``: hwave_sc does not accept the spin-resolved (9-column) Transfer format``

  **原因 :** ``hwave_sc`` は、7 列の ``Transfer`` しか読まない。

  **対処 :** 7 列のファイルを使う。スピンに依存するバンドには ``enable_spin_orbital = true`` を使う。

  **プログラム :** hwave_sc [エラー]

先行する RPA または FLEX の実行のファイル
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``hwave_sc`` は、以前の実行の感受率と、モードによってはグリーン関数を、\ ``path_to_output`` （または\ ``path_to_flex_output``\ ）から読む。\ ``chi0q`` や ``chiq`` のファイルがない場合は、Python 自身が、パスを示した\ ``FileNotFoundError`` として報告する。

- ``chi0q file '``\ *file*\ ``' does not contain the zero bosonic frequency (original index Nmat//2 =`` *n*\ ``; stored freq_index =`` *a*\ ``..``\ *b*\ ``). Regenerate chi0q with a matsubara_frequency range covering Nmat//2.``

  **原因 :** 静的なソルバーには ``chi0q`` の零振動数の成分が要るが、RPA の実行は別の振動数しか書いていない。

  **対処 :** 既定の ``matsubara_frequency`` （\ ``"center"``\ ）または ``"all"`` で、RPA を実行し直す。

  **プログラム :** hwave_sc [エラー]

- ``chi0q file '``\ *file*\ ``': shape`` *shape* ``matches no supported layout for norb =`` *n* ``and CellShape`` *cell*\ ``; the file is malformed or from a different system. Regenerate it with the current version.``

  **原因 :** ``chi0q`` のファイルが、別の格子または別の軌道の数のために書かれている。

  **対処 :** ``hwave_sc`` にも、RPA の実行と同じパラメータファイルを使う。

  **プログラム :** hwave_sc [エラー]

- ``dynamic Eliashberg requires the dressed green.npz from the FLEX run (the pair bubble G2 is built from it); none was found. Check [file.input] path_to_flex_output / [eliashberg] flex_green.``

  ``bond archive not found:`` *file* ``(post-processing needs a FLEX run with longitudinal_bond_channels = true and longitudinal_bond_output_full = true)``

  **原因 :** FLEX の実行のファイルが、\ ``hwave_sc`` が探す場所にない。

  **対処 :** FLEX の実行でそのファイルを書き（\ ``[file.output] green``\ 、またはメッセージに示されたオプション）、\ ``path_to_flex_output`` を確かめる。

  **プログラム :** hwave_sc [エラー]

- ``dynamic Eliashberg grid mismatch:`` *name* ``nmat=``\ *a* ``differs from config Nmat=``\ *b*

  ``green file '``\ *file*\ ``' was produced at beta =`` *a* ``but this run uses beta =`` *b*\ ``; the Matsubara grid for the pair bubble would be inconsistent. Use the producing run's temperature or regenerate the file.``

  ``bond archive`` *file*\ ``: nmat`` *a* ``!= this run's Nmat`` *b*

  **原因 :** FLEX の実行のファイルが、\ ``hwave_sc`` の実行とは別の ``Nmat`` または温度で書かれている。

  **対処 :** FLEX の実行と同じ ``T``\ 、\ ``Nmat``\ 、\ ``CellShape`` で ``hwave_sc`` を実行する。両方に同じパラメータファイルを使うのがいちばん簡単である。

  **プログラム :** hwave_sc [エラー]

- ``file '``\ *file*\ ``' holds sparse-IR node data (frequency_grid=sparse_ir_nodes); set [eliashberg] matsubara_basis = "ir" to consume it, or re-run FLEX with [mode.param] write_densified = true.``

  **原因 :** FLEX の実行は IR 基底を使い、\ ``hwave_sc`` は一様な松原の格子を使っている。

  **対処 :** ``[eliashberg]`` に ``matsubara_basis = "ir"`` を指定するか、FLEX の出力を ``write_densified = true`` で書く。

  **プログラム :** hwave_sc [エラー]

- ``FLEX chi_s and chi_c have different conventions ('``\ *a*\ ``' vs '``\ *b*\ ``'); they must come from the same run. Check flex_chi_s/flex_chi_c.``

  ``bond archive`` *file*\ ``: its bond channels`` *channels* ``are not the ones the interaction files declare; the post-processing must read the interaction files of the FLEX run that wrote the archive``

  ``the interaction files of this run do not reproduce the vertex of the FLEX run that wrote '``\ *file*\ ``'``

  **原因 :** ``hwave_sc`` が読むファイルが、ひとまとまりのものではない。別々の FLEX の実行のものであるか、相互作用のファイルが FLEX の実行のものと違う。

  **対処 :** 1 回の FLEX の実行の出力を 1 つのディレクトリにまとめ、その実行の相互作用のファイルで ``hwave_sc`` を実行する。

  **プログラム :** hwave_sc [エラー]

- *kind* ``'``\ *file*\ ``' was written by a spin-orbital run (spin_orbital = True) and cannot be used without [mode] enable_spin_orbital = true``

  ``chi0q file '``\ *file*\ ``' has no spin_orbital marker, so it cannot be told from a non-spin-orbital chi0q of the same shape.``

  **原因 :** ``enable_spin_orbital = true`` の実行のファイルを、その設定のない実行が読んでいる。またはその逆である。

  **対処 :** 2 つの実行で同じ ``enable_spin_orbital`` を使う（\ :ref:`sc_so_archive_checks` を参照）。

  **プログラム :** hwave_sc [エラー]

- ``chi0q file '``\ *file*\ ``' holds a different bubble for each spin (largest difference`` *a*\ ``, largest element`` *b*\ ``): the RPA run that wrote it had a spin-dependent band.``

  ``green file '``\ *file*\ ``' carries`` *n* ``spin blocks whose contents differ (block`` *i* ``!= block 0).``

  **原因 :** ``enable_spin_orbital`` なしの ``hwave_sc`` は、常磁性の状態を扱う。ファイルは、スピンに依存するバンド（磁気的な ``trans_mod`` / ``green_init``\ 、または ``Extern`` の外場）の実行のものである。

  **対処 :** 常磁性の実行を使う。磁気的な状態には ``enable_spin_orbital = true`` を使う（\ :ref:`sc_spin_polarized` を参照）。

  **プログラム :** hwave_sc [エラー]

固有値
^^^^^^

- ``The Eliashberg eigen-solver did not converge: no leading eigenvalue was obtained (written as NaN with eigen_converged = false).``

  ``Failed to converge after`` *n* ``iterations: the iteration reports no eigenvalue (NaN).``

  ``arnoldi: no leading eigenvalue is reported (NaN, eigen_converged = false).``

  **原因 :** ソルバーは、保証できる固有値を見つけられなかった。出力ファイルは、固有値を ``NaN``\ 、\ ``eigen_converged = false`` として書かれ、終了ステータスは 3 になる。収束していない値が、収束したものとして報告されることはない。

  **対処 :** メッセージの最後の助言に従う。反復の代わりに ``solver_mode = "eigenvalue"``\ 、\ ``spectral_shift = "auto"``\ 、別の ``init_gap``\ 、またはより大きい ``max_iter`` や ``num_eigenvalues`` を試す（\ :ref:`sc_eigen_convergence` を参照）。

  **プログラム :** hwave_sc [エラー]

- ``No computed eigenpair matches the requested '``\ *parity*\ ``' parity; the reported leading gap belongs to the other channel. Increase num_eigenvalues or check the pairing_type.``

  *solver*\ ``: no computed eigenpair passed the '``\ *channel*\ ``' channel match (more than half the weight in the channel).``

  **原因 :** 計算された固有ベクトルのどれも、指定された ``pairing_type`` の対称性を持っていない。

  **対処 :** ``num_eigenvalues`` を大きくする。

  **プログラム :** hwave_sc [警告]

- ``Leading eigenvalue Re(lambda)=``\ *value* ``is negative; if a positive (attractive) mode is expected, set [eliashberg] spectral_shift="auto" so the largest-REAL eigenvalue is selected instead of the largest-magnitude one.``

  **原因 :** 絶対値が最大の固有値が負（斥力的）である。それより絶対値の小さい引力的なモードがあるかもしれないが、探されていない。

  **対処 :** ``spectral_shift = "auto"`` を指定する。

  **プログラム :** hwave_sc [警告]

- ``The leading channel eigenvalues form a complex-conjugate pair to numerical precision. The gap corresponds to the member with positive imaginary part, listed first.``

  **原因 :** 先頭の 2 つの固有値が複素共役になっている。物理的な場合もあれば、松原振動数が少なすぎることの影響の場合もある。

  **対処 :** ``Nmat`` を大きくして、虚部が残るかどうかを見る（\ :ref:`sc_dynamic_channels` を参照）。

  **プログラム :** hwave_sc [警告]

- ``Initial gap has no component in the '``\ *parity*\ ``' parity sector; choose an init_gap of the matching parity (even for singlet, odd for triplet).``

  ``seed_eigenvector has Nmat=``\ *a* ``but this run uses Nmat=``\ *b*\ ``; eigenvector continuation requires the same uniform Matsubara grid and CellShape.``

  **原因 :** 開始ベクトルが合わない。\ ``init_gap`` のパリティが ``pairing_type`` と逆であるか、\ ``seed_eigenvector`` のファイルが別の格子の実行のものである。

  **対処 :** パリティの合う ``init_gap`` を選ぶ。シード固有ベクトルについては :ref:`sc_seed_eigenvector` を参照。

  **プログラム :** hwave_sc [エラー]

- ``dynamic Eliashberg estimated peak`` *x* ``GiB exceeds the limit`` *y* ``GiB``

  **原因 :** 動的なソルバーは、配列を確保する前に必要なメモリを見積もり、\ ``mem_limit_gb`` か、その時点で空いているメモリの 80 % を超えるなら拒否する。エラーの種類は ``MemoryError`` である。

  **対処 :** ``Nmat`` または k 点の数を減らす。同じノードで同時に走らせるジョブを減らす。または ``mem_limit_gb`` を指定する（0 で検査を止める）。

  **プログラム :** hwave_sc [エラー]

.. _troubleshooting_tsweep:

hwave_tsweep（温度の掃引）
--------------------------

``hwave_tsweep`` は、最初の温度の前に入力の全体を検査するので、多くの誤りはすぐにトレースバックで止まる。セクションやキーの名前の誤りと、値の誤りはログ行になり（\ :ref:`troubleshooting_toml`\ ）、終了ステータスは 1 である。掃引の途中である温度が失敗すると、要約のファイルに記録され（\ ``status = error``\ ）、終了ステータスは 1 になる。\ :ref:`sc_tsweep` を参照。

- ``[continuation] a sweep needs either `temperatures` or `T_start`/`T_stop`/`num` (+ optional `spacing`).``

  ``[continuation] num must be >= 1, got 0.``

  **原因 :** ``[continuation]`` セクションが、温度を定めていない。

  **対処 :** ``temperatures`` をリストで与えるか、\ ``T_start``\ 、\ ``T_stop``\ 、\ ``num`` を与える。

  **プログラム :** hwave_tsweep [エラー]

- ``run_eliashberg=true but the base config has no [eliashberg] section; add [eliashberg] or set [continuation] run_eliashberg = false.``

  ``[eliashberg] solver_mode =`` *value* ``cannot drive a temperature sweep``

  **原因 :** 掃引は各温度でエリアシュベルグ方程式を解くので、\ ``solver_mode = "eigenvalue"`` （または ``"both"``\ ）の ``[eliashberg]`` セクションが要る。

  **対処 :** ``[eliashberg]`` を直す。FLEX だけの掃引なら ``run_eliashberg = false`` とする。

  **プログラム :** hwave_tsweep [エラー]

- ``A static sweep with chi0q_mode = "load" (the default) reads chi0q from the output of each rung. Set [file.output] chi0q = "chi0q" so FLEX writes it.``

  ``The pairing step reads [eliashberg]`` *key* ``=`` *name* ``in '``\ *dir*\ ``', but the FLEX step does not write it.``

  **原因 :** 各温度で、\ ``hwave_sc`` は同じ温度の FLEX が書くファイルを読む。\ ``[eliashberg]`` が読むファイルを、\ ``[file.output]`` が FLEX に書かせていない。

  **対処 :** ``[eliashberg]`` が使う名前で、その出力を ``[file.output]`` に加える。

  **プログラム :** hwave_tsweep [エラー]

- ``[eliashberg]`` *key* ``=`` *name* ``would overwrite the`` *kind* *file* ``of the FLEX step ([file.output]`` *key2*\ ``) in '``\ *dir*\ ``'; choose a different name.``

  **原因 :** 1 つの温度の 2 つのファイルが、同じ名前になる。

  **対処 :** 別の名前を付ける。

  **プログラム :** hwave_tsweep [エラー]

- ``resume requested but no`` *file* ``was found in the output directory; cannot prove existing rungs belong to this sweep. Run without resume to start fresh.``

  ``resume ladder mismatch: the existing sweep ran`` *a* ``but this run resolves to`` *b*\ ``. Ladders must be identical (and finite) to resume.``

  **原因 :** ``--resume`` が掃引を続けるのは、出力ディレクトリが同じ入力（同じ温度、パラメータ、相互作用のファイル）で書かれている場合だけである。

  **対処 :** ``--resume`` なしで始め直す。古い結果を残すなら、新しい出力ディレクトリを使う。

  **プログラム :** hwave_tsweep [エラー]

- ``rung`` *i* ``T=``\ *T* ``failed at`` *stage*\ ``:`` *detail*

  *n* ``temperature(s) of the sweep failed:`` *list*

  **原因 :** ある温度の FLEX またはエリアシュベルグの計算がエラーを出した。\ *detail* はその計算のメッセージなので、上の節で調べる。\ ``--keep-going`` を付けていなければ掃引はそこで止まり、どちらの場合も終了ステータスは 1 になる。FLEX が収束しなかっただけの場合はエラーではない。その行は ``status = not_converged``\ 、\ ``flex_converged = 0`` になり、その自己エネルギーは次の温度に引き継がれる。

  **対処 :** 原因を直して再開する。どの行を使う前にも、要約の ``status`` と ``flex_converged`` の列を確かめる。

  **プログラム :** hwave_tsweep [エラー]

- *file* ``records eigen_converged = false: the eigen-solver did not converge or no computed state belongs to the channel (in that case increase num_eigenvalues)``

  **原因 :** この温度で、\ ``hwave_sc`` は固有値を得られなかった（\ :ref:`troubleshooting_sc` を参照）。その行は ``status = error``\ 、固有値 ``nan`` として記録される。

  **対処 :** ``num_eigenvalues`` を大きくするか、固有値ソルバーについての助言に従う。

  **プログラム :** hwave_tsweep [エラー]

- ``expected sigma`` *name* ``missing or corrupt in`` *dir*\ ``; next rung cold-starts``

  **原因 :** 前の温度の自己エネルギーを出発点として使えない。次の温度は自己エネルギー 0 から始まり、別の解に収束するか、収束しないことがある。

  **対処 :** その温度のログで理由を調べる（中断された実行、ディスクの容量不足など）。それより下の温度の結果は、連鎖が途切れなかった掃引と比べる。

  **プログラム :** hwave_tsweep [警告]

.. _troubleshooting_tools:

ツール
------

hwave.results（Python から結果を読む）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``hwave.results`` の関数は、専用のクラスの例外（\ ``MissingOutputError``\ 、\ ``MissingConfigError``\ 、\ ``AmbiguousRunError``\ 、\ ``UnsupportedLayoutError``\ ）を送出する。例外の文面の最後には、何を渡すか、何を変えるかを述べるヒントが括弧に入っている。同じヒントは属性 ``hint`` にもある。

- ``input TOML file not found:`` *path*

  *path* ``is a directory``

  ``no H-wave input and no recognised output in`` *dir*

  *n* ``H-wave input files in`` *dir*\ ``:`` *names*

  **原因 :** ``open_run`` は実行のパラメータファイルを受け取る。\ ``discover_run`` は、パラメータファイルがちょうど 1 つ（または認識できる出力ファイル）あるディレクトリを受け取る。

  **対処 :** ``open_run`` にパラメータファイルを渡すか、\ ``discover_run`` に ``input_file=`` を渡す。

  **プログラム :** hwave.results [エラー]

- ``output`` *key* ``is not configured in`` *file* ``(configured outputs:`` *keys*\ ``)``

  ``output`` *key*\ ``: file`` *path* ``does not exist; outputs were resolved against`` *dir* ``(base directory source:`` *source*\ ``)``

  **原因 :** 指定した出力がパラメータファイルの ``[file.output]`` に書かれていないか、ファイルがパラメータファイルの示す場所にない。相対パスは、H-wave を起動したディレクトリから解決される。

  **対処 :** その出力を ``[file.output]`` に加えて実行し直す。H-wave を別のディレクトリから起動した場合は ``base_dir=`` を渡す。

  **プログラム :** hwave.results [エラー]

- ``this reader needs the input file of the run; the run at`` *dir* ``was opened without one``

  **原因 :** 実行が、出力ディレクトリだけから開かれている。その方法で読めるのは、エネルギーと収束の状態だけである。ほかの読み込み関数には、格子とパラメータが要る。

  **対処 :** ``open_run(パラメータファイル)`` で実行を開く。

  **プログラム :** hwave.results [エラー]

- ``output`` *key* ``is not from this run: the run performed no SCF step, and the solver then writes no output other than the status file``

  ``files from different runs:`` *a* ``and`` *b* *detail*

  **原因 :** 出力ディレクトリに、複数の実行のファイルが入っている。たとえば、\ ``IterationMax = 0`` の実行の状態のファイルの横に、以前の実行の結果がある。

  **対処 :** パラメータの点ごとに 1 つの出力ディレクトリを使い、空のディレクトリで実行し直す。

  **プログラム :** hwave.results [エラー]

- *file* ``has no momentum_convention marker (written before the marker was added)``

  *file* ``has no eigen_converged marker: it was written before the eigen reporting contract, and its value may not be an eigenvalue``

  **原因 :** ファイルが古いバージョンの H-wave で書かれていて、読み込み関数が必要とする規約を記録していない。

  **対処 :** ヒントにある場合は ``legacy=True`` を渡し、\ ``meta`` に並ぶ仮定を読む。そうでなければファイルを計算し直す。

  **プログラム :** hwave.results [エラー]

- *file* ``holds an IR-native frequency axis (sampling nodes, no freq_index), which hwave.results does not read``

  *file* ``is a compact pair-space archive, which holds no full orbital legs;`` *hint*

  **原因 :** ファイルが、\ ``hwave.results`` では読めないコンパクト形式の FLEX の出力である。

  **対処 :** ``write_densified = true`` （1 つ目）または ``[file.output] chi_full = true`` （2 つ目）を付けて FLEX を実行する。

  **プログラム :** hwave.results [エラー]

- *function* ``needs the optional packages of hwave[``\ *extra*\ ``]:`` *problems*\ ``.``

  **原因 :** 図の作成には matplotlib が、NetCDF への書き出しには h5netcdf、h5py、xarray が、メッセージに示されたバージョンの範囲で必要である。これらは、H-wave と一緒には既定でインストールされない。

  **対処 :** メッセージに表示された ``pip install`` のコマンドを実行する（\ :ref:`results_plots` と :ref:`results_export` を参照）。

  **プログラム :** hwave.results [エラー]

- ``the export destination exists; export writes a new directory``

  ``export: entries skipped (their readers refused):`` *names*\ ``; see metadata.json "skipped"``

  **原因 :** ``export`` は、まだ存在しないディレクトリに書く（1 つ目、エラー）。2 つ目は書き出しの後の警告で、いくつかの出力が読めず、書き出したものに含まれていない。

  **対処 :** 新しい書き出し先を指定する。警告については、\ ``metadata.json`` の ``"skipped"`` を読む。\ ``strict=True`` を渡すと、そのような出力が最初に現れたところで止まる。

  **プログラム :** hwave.results [エラーまたは警告]

- ``Geometry file`` *file*\ ``: the lattice does not have the symmetry of`` *group*\ ``:`` *detail*

  *file*\ ``: the k mesh (CellShape) is not invariant under`` *group*\ ``:`` *detail*

  **原因 :** ``gap_symmetry`` に、格子または k 点の格子が持たない点群が指定されている。

  **対処 :** 格子が持つ群を選ぶ。\ ``lattice_point_groups`` がそれを並べる（\ :ref:`results_symmetry` を参照）。

  **プログラム :** hwave.results [エラー]

python -m hwave.initial（UHFk の初期状態）
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

このコマンドは ``error:`` に続けてメッセージを表示し、終了ステータス 1 で終わる。\ ``check`` は代わりに\ ``refused:`` と表示する。\ :ref:`initial_states` を参照。

- *path*\ ``: expected exactly one *.toml input, found`` *n*

  *path*\ ``: the only *.toml input,`` *file* ``(mode`` *mode*\ ``), is not a UHFk input``

  **原因 :** ``prepare`` は、UHFk のパラメータファイルか、それがちょうど 1 つあるディレクトリを受け取る。

  **対処 :** UHFk のパラメータファイルそのものを渡す。

  **プログラム :** hwave.initial [エラー]

- ``SubShape`` *sub* ``is not compatible with CellShape`` *cell*\ ``: every CellShape component must be a multiple of the SubShape component, and the solver aborts otherwise (``\ *detail*\ ``)``

  ``The input sets no SubShape, so UHFk uses SubShape = CellShape (one supercell, the Gamma point only); give the candidate SubShape list explicitly.``

  **原因 :** 候補の状態は副格子の上に作られるが、使える ``SubShape`` が分からない。

  **対処 :** ``CellShape`` を割り切る値で ``--subshape Bx,By,Bz`` を渡す。

  **プログラム :** hwave.initial [エラー]

- *dir*\ ``: not empty and holds no`` *file* ``of hwave.initial; give an empty or new directory``

  *dir*\ ``: written by another prepare command or for other inputs:`` *detail*\ ``. Give a new directory, or repeat the command that wrote it``

  **原因 :** ``prepare`` の作業ディレクトリが、別のものに使われている。

  **対処 :** 新しいディレクトリを指定する。

  **プログラム :** hwave.initial [エラー]

- *file*\ ``: shape`` *shape* ``does not fit this input: expected`` *expected*

  *file*\ ``:`` *key*\ ``: the file was written for`` *key2* *a*\ ``, the input`` *input* ``has`` *b*

  *file*\ ``: trace: the electron number is`` *n*\ ``, the input's Ncond is`` *Ncond*

  **原因 :** ``check`` が、初期状態のファイルがそのパラメータファイルのものでないことを見つけた。別の格子、\ ``SubShape``\ 、\ ``enable_spin_orbital``\ 、または電子数である。

  **対処 :** このパラメータファイルに対して、\ ``prepare`` でファイルを書き直す。

  **プログラム :** hwave.initial [エラー]

hwave_dos と hwave_sigma_split
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

- ``Input file does not exist``

  ``libtetrabz is not installed. Please install libtetrabz and try again.``

  ``matplotlib is not installed. Please install matplotlib and try again.``

  **原因 :** ``hwave_dos`` には、UHFk の実行のパラメータファイルとパッケージ ``libtetrabz`` が要る。\ ``--plot`` には ``matplotlib`` も要る。どちらも、H-wave と一緒には既定でインストールされない。\ ``matplotlib`` だけがない場合、\ ``dos.dat`` はすでに書かれている。

  **対処 :** ``pip`` でパッケージをインストールする。

  **プログラム :** hwave_dos [エラー]

- ``--subtract-mu requested but no ChemicalPotential was found in '``\ *file*\ ``'; proceeding with the raw eigenvalue axis (Fermi level NOT at 0).``

  **原因 :** UHFk の実行のエネルギーのファイルを読めないか、そこに ``ChemicalPotential`` の行がない（たとえば古いバージョンで書かれている）ので、エネルギーの軸はずらされない。

  **対処 :** ``[file.output]`` に ``energy`` を指定して UHFk を実行し直す。または、フェルミ準位が 0 ではなく、それ自身の位置にあるものとして状態密度を読む。

  **プログラム :** hwave_dos [警告]

- ``output '``\ *file*\ ``' exists; pass --force to overwrite``

  ``'``\ *file*\ ``' carries sigma_convention=``\ *value*\ ``; only a total-form archive (no marker or "total") can be converted``

  ``exactly one static source is required (--static, --zero-static or --uhfk-trans-mod)``

  **原因 :** ``hwave_sigma_split`` は、FLEX の自己エネルギーを ``flex_hartree_fock = true`` で読める形に変換する。\ ``ERROR`` の行を 1 つ表示し、終了ステータス 1 で終わる。

  **対処 :** オプションについては :ref:`flex_bond_hf_tutorial` を参照。

  **プログラム :** hwave_sigma_split [エラー]

.. _troubleshooting_internal:

Python インターフェースのメッセージ
-----------------------------------

次のメッセージは、コマンドラインからは現れない。同じ条件を、起動の部分が先に検査するためである。ソルバーのクラスを Python から直接使うときに現れることがある。

- ``Neither input_dict nor input_file are passed``

  ``Both input_dict and input_file are passed``

  **原因 :** ``hwave.qlms.run`` は、辞書かパラメータファイルの名前のどちらか一方を受け取る。

  **プログラム :** hwave.qlms.run [エラー]

- ``mode.``\ *key* ``is not defined.``

  ``mode.``\ *key* ``in mode section is incorrect:`` *values*\ ``.``

  ``Parameter check failed for info_mode.``

  **原因 :** ソルバーのクラスに渡した ``[mode]`` のテーブルに ``mode`` がないか、\ ``UHFr`` と ``UHFk`` 以外の値になっている。

  **プログラム :** UHFr, UHFk [エラー]

- ``Get_param: key must be mod or ham or output.``

  **原因 :** 入力の読み込みクラスの ``get_param`` が、知られていない名前で呼ばれた。

  **プログラム :** UHFr, UHFk [エラー]

- ``key`` *key* ``is wrong!``

  **原因 :** ``UHFr`` に渡したハミルトニアンに、UHFr が知らない種類の相互作用がある。

  **プログラム :** UHFr [エラー]

このページになく、入力の何を変えればよいかを自分で述べてもいないメッセージは、おそらくプログラムの内部の整合性の検査である。パラメータファイル、入力ファイル、ログの全体を添えて、https://github.com/issp-center-dev/H-wave/issues に報告してほしい。
