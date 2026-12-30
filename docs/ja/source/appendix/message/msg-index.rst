エラーメッセージ一覧
=====================

- ``mode is not defined in [mode].``

  **説明 :** パラメータファイルの\ ``[mode]``\ セクションに\ ``mode``\ パラメータが指定されていない。

  **モード :** main

- ``Get_param: key must be mod or ham or output.``

  **説明 :** ``get_param()``\ の引数が不正

  **モード :** UHFr (read_input)

- ``duplicate items found in`` *file*

  **説明 :** *file* に重複するエントリがある

  **モード :** UHFr (read_input)

- ``incorrect number of lines in`` *file* ``: expected=`` *N* ``, found=`` *M*

  **説明 :** 入力ファイルの行数とファイル内の行数指定が異なっている

  **モード :** UHFr (read_input)

- ``Unknown keyword`` *keyword*

  **説明 :** ``[file.input.interaction]``\ に不明なキーワードがある

  **モード :** UHFk (read_input_k)

- ``initial and initial_uhf can not be specified simultaneously.``

  **説明 :** ``initial``\ と\ ``initial_uhf``\ は同時に指定できない

  **モード :** UHFk (read_input_k)

- ``read_input_k: file`` *file* ``not found``

  **説明 :** *file* が存在しない

  **モード :** UHFk (read_input_k)

- ``read_input_k:`` *file*\ ``: row`` *i s j t* ``appears twice with different values`` *v1* ``and`` *v2* ``(tolerance 1e-10)``

  **説明 :** ``initial_uhf``\ のファイル *file* で行 *i s j t* が繰り返され、その値の差が\ :math:`10^{-10}`\ を超えている。その行の値を 1 つにしてください

  **モード :** UHFk (read_input_k)

- ``Get_param: key must be mod or ham or output.``

  **説明 :** ``get_param()``\ の引数が不正

  **モード :** UHFk (read_input_k)

- ``read_geom: file`` *file* ``not found``

  **説明 :** ``Geometry``\ に指定されているファイル *file* が存在しない

  **モード :** UHFk (wan90)

- ``Ncond must satisfy 0 <= Ncond <= Nstate (``\ *Nstate*\ ``): Ncond=``\ *Ncond*

  **説明 :** 電子数が負、または一粒子状態の数を超えている（\ ``trustme_interaction_range = true``\ では警告）

  **モード :** UHFr, UHFk

- ``mode.param.2Sz must be an integer or "free":`` ...

  **説明 :** ``2Sz``\ が整数でない、有限でない、または数値でない。\ ``trustme_interaction_range = true``\ のときも停止します。

  **モード :** solver base

- ``Ncond must be an integer when 2Sz is fixed:`` ...

  **説明 :** 整数でない電子数（\ ``Ncond``\ の値、または\ ``Ncond_round_mode = "as-is"``\ のときの\ ``filling``\ から得た値）は、各スピンの電子数に分けられません。\ ``trustme_interaction_range = true``\ のときも停止します。

  **モード :** UHFr, UHFk

- ``Ncond must be an integer at T = 0:`` ...

  **説明 :** ``T = 0``\ では整数個の状態を占有します。\ ``T``\ を0より大きくする（\ ``2Sz``\ を固定しない場合）か、\ ``filling``\ を使う場合は\ ``Ncond_round_mode``\ に\ ``"round"``\ などの丸めを指定してください。\ ``trustme_interaction_range = true``\ のときも停止します。

  **モード :** UHFr, UHFk

- ``unknown initial_mode`` ...

  **説明 :** ``initial_mode``\ の値が、メッセージに示された値のいずれでもありません。

  **モード :** UHFk

- ``2Sz must satisfy |2Sz| <= min(Ncond, Nstate - Ncond)`` ...

  **説明 :** 指定した\ ``Ncond``\ と\ ``2Sz``\ では、一方のスピンの電子数が負、またはそのスピンの状態数を超える（\ ``trustme_interaction_range = true``\ では警告）

  **モード :** UHFr, UHFk

- ``[file.output] values must be file names (strings); got`` ...

  **説明 :** 出力ファイル名が文字列でない。計算を始める前に終了する

  **モード :** UHFr, UHFk, RPA, FLEX

- ``mode.param.2Sz must be even(odd) when Ncond is even(odd).``

  **説明 :**  パラメータ\ ``2Sz``\ と\ ``Ncond``\ の偶奇が一致していない

  **モード :** solver base

- ``range check for`` *type* ``failed.``

  **説明 :** *type* の値が範囲外

  **モード :** UHFk

- ``initial_uhf: rows (``\ *i s j t*\ ``) and (``\ *i' s j' t*\ ``) give the same element G[...](d=[...]) with different values`` *v1* ``and`` *v2* ``(tolerance 1e-10)``

  **説明 :** ``initial_uhf``\ の 2 つの行が初期グリーン関数の同じ要素を与え (たとえば変位を\ ``CellShape``\ を法として取ると\ ``j``\ と\ ``j'``\ が同じサイトになる)、その値の差が\ :math:`10^{-10}`\ を超えている。\ ``d``\ はその変位です。\ ``geometry_uhf``\ と\ ``CellShape``\ がファイルと合っているか確認し、その要素の値を 1 つにしてください

  **モード :** UHFk

- ``_check_cellsize failed. interaction range exceeds cell shape.``

  **説明 :** 相互作用項の並進ベクトルが CellShape 内に収まっていない

  **モード :** UHFk

- ``Hermiticity check failed: |T_ba(-r)^* - T_ab(r)| =`` *val*

  **説明 :** Transfer項が Hermite でない

  **モード :** UHFk

- ``Parameter range check failed for param_mod.``

  **説明 :** [mode.param] のパラメータの値が範囲外

  **モード :** solver base

- ``Parameter check failed for param_mod.``

  **説明 :** [mode.param] のパラメータが不正

  **モード :** solver base

- ``Hermite check failed for`` *type*

  **説明 :** *type* が Hermite でない

  **モード :** UHFr

- ``Parameter check failed for info_mode.``

  **説明 :** [mode] のパラメータが不正

  **モード :** solver base

- ``value not integer``

  **説明 :** パラメータの値が整数ではない

  **モード :** RPA

- ``Lattice initialization failed: 'CellShape' not found.``

  **説明 :** [mode.param] に\ ``CellShape``\ が指定されていない

  **モード :** RPA

- ``Ncond must be greater than zero: Ncond=`` *Ncond*

  **説明 :** ``Ncond``\ に0以上の値が指定されていない

  **モード :** RPA

- ``Nmat must be greater than zero: Nmat=`` *Nmat*

  **説明 :** ``Nmat``\ に0以上の値が指定されていない

  **モード :** RPA

- ``RPA._find_mu: not converged. abort``

  **説明 :** ``mu``\ の計算が収束しなかった

  **モード :** RPA

- ``SubShape is not compatible with CellShape.``

  **説明 :** 副格子の指定が不正

  **モード :** RPA

- ``T must be greater than or equal to zero: T=`` *T*

  **説明 :** ``T``\ に 0以上の値が指定されていない

  **モード :** RPA

- ``both mu and Ncond or filling are specified``

  **説明 :** ``mu``\ と\ ``Ncond``\ または\ ``filling``\ が同時に指定されている

  **モード :** RPA

- ``dimension of CellShape must be one, two, or three.``

  **説明 :** ``CellShape``\ の指定が不正

  **モード :** RPA

- ``dimension of SubShape does not match with that of CellShape.``

  **説明 :** 副格子の指定が不正

  **モード :** RPA

- ``invalid CellShape.``

  **説明 :** CellShapeの指定が不正

  **モード :** RPA

- ``invalid SubShape.``

  **説明 :** SubShapeの指定が不正

  **モード :** RPA

- ``none of mu, Ncond, nor filling is specified``

  **説明 :** ``mu``\ または\ ``Ncond``, ``filling``\ のいずれも指定されていない

  **モード :** RPA

- ``read_chi0q failed:`` *info*

  **説明 :** ``chi0q``\ の読み込みに問題があった

  **モード :** RPA

- ``round_to_int: unknown mode`` *mode*

  **説明 :** 丸めモードの指定が不正

  **モード :** RPA

- ``unexpected data size`` *error*

  **説明 :** データサイズが不正

  **モード :** RPA

- ``mode is not defined in [mode].``

  **説明 :** ``[mode]``\ に mode パラメータが指定されていない

  **モード :** RPA

- ``orbital index check failed for`` *type*

  **説明 :** 軌道のインデックスが不正

  **モード :** UHFk

- ``initial green function in coord space requires geometry.dat``

  **説明 :** 実空間でのグリーン関数の読み込みは\ ``geometry.dat``\ を同時に指定する必要がある

  **モード :** UHFk

- ``CellShape is missing. abort``

  **説明 :** ``CellShape``\ パラメータが指定されていない

  **モード :** UHFk

- ``Ncond or Nelec is missing. abort``

  **説明 :** ``Ncond``\ または\ ``Nelec``\ パラメータが指定されていない

  **モード :** UHFk

- ``SubShape is not compatible with CellShape. abort``

  **説明 :** 副格子の指定が不正

  **モード :** UHFk

- ``_check_orbital_index failed. invalid orbital index found in interaction definitions.``

  **説明 :** 相互作用定義ファイルの軌道インデックスが不正

  **モード :** UHFk

- ``_save_greenone: onebodyg_uhf and geometry_uhf are required``

  **説明 :** ``onebodyg_uhf``\ と\ ``geometry_uhf``\ が指定されていない

  **モード :** UHFk

- ``find mu: not converged. abort``

  **説明 :** ``mu``\ の計算が収束しなかった

  **モード :** UHFk

- ``range check failed for Initial``

  **説明 :** ``Initial``\ の指定が不正

  **モード :** UHFr

- ``OneBodyG is required to output green function.``

  **説明 :** グリーン関数の出力のための\ ``OneBodyG``\ の指定がない

  **モード :** UHFr

- ``hermite check failed for Initial``

  **説明 :** ``Initial``\ が Hermite でない

  **モード :** UHFr

- ``Range check failed for Transfer``

  **説明 :** ``Transfer``\ 定義ファイルのインデックスが範囲外

  **モード :** UHFr

- ``Range check failed for`` *type*

  **説明 :** *type* 定義ファイルのインデックスが範囲外

  **モード :** UHFr

- ``parameter range check failed.``

  **説明 :** パラメータの値が不正

  **モード :** UHFr

- ``mode is incorrect: mode=`` *mode*

  **説明 :** ``mode``\ の指定が不正

  **モード :** 共通（終了ステータス 1）

- ``mode.param.`` *key* ``must be greater than`` *value*

  **説明 :** パラメータ *key* の値が不正

  **モード :** solver base [warning]

- ``"mode.param.`` *key* ``must be smaller than`` *value*

  **説明 :** パラメータ *key* の値が不正

  **モード :** solver base [warning]

- ``mode.param.`` *key* ``is not defined.``

  **説明 :** パラメータ *key* が設定されていない

  **モード :** solver base [warning]

- ``mode.`` *key* ``in mode section is incorrect:`` *values*

  **説明 :** ``[mode]``\ セクションの\ ``mode``\ パラメータの値が不正

  **モード :** solver base [warning]

- ``mode.`` *key* ``is not defined.``

  **説明 :** ``[mode]``\ セクションに\ ``mode``\ パラメータが指定されていない

  **モード :** solver base [warning]

- ``TRUST-ME mode enabled. parameter checks are relaxed``

  **説明 :** ``TRUST-ME``\ モードが有効。パラメータのチェックを行わない

  **モード :** solver base [warning]

- ``value not integer``

  **説明 :** 設定値が整数でない

  **モード :** RPA [warning]

- ``mode is incorrect: mode=`` *mode*

  **説明 :** ``mode``\ パラメータの値が不正

  **モード :** RPA (``hwave.solver.rpa``\ 、終了ステータス 1)

- ``2Sz-fixed mode: the interaction term(s)`` *terms* ``do not conserve S_z and are ignored under a fixed 2Sz`` ...

  **説明 :** ``2Sz``\ を固定すると、相互作用項 *terms* (``PairLift``) は平均場ハミルトニアンのスピン非対角成分にしか寄与せず、スピンブロック構造によって取り除かれる。計算はこれらの項なしで続く。含めるには\ ``2Sz``\ を指定しないか、\ ``2Sz = "free"``\ を指定する

  **モード :** UHFk [warning]

- ``FATAL: 2Sz=`` *value* ``. 2Sz should be even for calculating fij``

  **説明 :** :math:`f_{ij}`\ の計算で\ ``2Sz``\ は偶数でなければならない

  **モード :** UHFr [warning]

- ``FATAL: Ne=`` *value* ``. Ne should be even for calculating fij``

  **説明 :** :math:`f_{ij}`\ の計算で\ ``Ne``\ は偶数でなければならない

  **モード :** UHFr [warning]

- ``NOT IMPLEMENTED: Sz even and Sz != 0: this case will be implemented in near future``

  **説明 :** :math:`f_{ij}`\ の計算で\ ``Sz``\ が 0以外の偶数の場合は未サポート

  **モード :** UHFr [warning]

- ``key`` *key* ``is wrong!``

  **説明 :** キーワード *key* が不正

  **モード :** UHFr [warning]

- ``UHFr calculation is failed: rest=`` *residue* ``, eps=`` *eps*

  **説明 :** UHFr の計算が収束しなかった

  **モード :** UHFr [warning]


- ``dynamic Eliashberg grid mismatch: nmat differs``

  **説明 :** FLEX 出力ファイル（``chiq_s.npz`` / ``chiq_c.npz`` / ``green.npz``\ ）に
  保存された松原振動数の数（``Nmat``\ ）が、現在の計算の\ ``[mode.param] Nmat``\ と
  異なる。一致する\ ``Nmat``\ で FLEX 出力を再生成するか、``Nmat``\ を保存値に合わせること。

  **モード :** RPA (hwave_sc, dynamic Eliashberg) [error]

- ``[file.input.interaction] unknown key(s):`` *keys*

  **説明 :** テーブルのキーがk空間の入力のキーではない（使えるキーはメッセージに示される）。
  綴りを直すこと。大文字・小文字は区別しない。

  **モード :** RPA (hwave_sc) [error]

- ``[eliashberg]`` *key* ``is given more than once with different spellings (``\ *spellings*\ ``); keys are case-insensitive.``

  **説明 :** ``[eliashberg]``\ のテーブルが、一つのキーを大文字・小文字の表記を変えて二度書いている。
  どちらか一方だけを残すこと。\ ``hwave_tsweep``\ と、FLEX 実行内のペアリング
  （\ ``longitudinal_bond_pairing``\ ）も、このようなテーブルを拒否する。
  スピン軌道モードの\ ``hwave_sc``\ は、拒否せずに最後のものを使う。

  **モード :** RPA (hwave_sc), FLEX [error]

- ``Configuration keys to correct for hwave_sc:`` *messages*

  **説明 :** 表示された\ ``[eliashberg]``\ 、\ ``[mode]``\ 、\ ``[mode.param]``\ のキーが、
  未知の名前であるか、誤ったセクションにあるか、\ ``hwave_sc``\ が参照しない大文字・小文字の表記である
  （\ ``[mode.param]``\ のキー）。
  該当するキーを直すこと。

  **モード :** RPA (hwave_sc) [warning]
