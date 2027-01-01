.. highlight:: none

.. _Subsec:green_uhfk:

green
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

一体グリーン関数\ :math:`\langle c_{i\sigma_1}^{\dagger}c_{j\sigma_2}^{\phantom{\dagger}}\rangle`\ の計算結果をnpz形式で出力します。
ファイル名は、環境設定ファイルの中の\ ``file.output``\ セクションでキーワード\ ``green``\ を用いて指定された文字列(以下、\ ``green_str``)を用いて、\ ``green_str.npz``\ という名前で出力されます。

データはキー\ ``green``\ にバインドされます。
データ配列は\ ``ndarray(r, s, a, t, b)``\ で、インデックスは以下のとおりです。

-  ``r``: 並進ベクトル\ :math:`[r_x\ r_y\ r_z]`\ を1次元化したインデックスで、``r`` :math:`= r_z + N_z \cdot (r_y + N_y r_x)`
-  ``a``, ``b``: 軌道のインデックス\ :math:`\alpha, \beta`
-  ``s``, ``t``: スピンのインデックス\ :math:`\sigma_1, \sigma_2`

要素の値は
:math:`G(r,s,a,t,b) = \langle c_{\vec{r}\,\alpha\sigma_1}^{\dagger} c_{\vec{0}\,\beta\sigma_2}^{\phantom{\dagger}}\rangle`\ です。
つまり、\ :math:`\vec{r} = \vec{R}_i - \vec{R}_j`\ は消滅演算子のセルから見た生成演算子のセルの位置です（\ ``CellShape``\ を法とします）。

``enable_spin_orbital = true``\ の場合も配列は 5 次元ですが、\ ``s``\ と\ ``t``\ の長さは 1 で、
``a``, ``b``\ はスピン軌道インデックス\ :math:`2\alpha + \sigma`\ （Transfer ファイルと同じ並び順、0 始まり）です。

キー\ ``momentum_convention``\ には文字列\ ``"e_plus_ikR"``\ が格納されます。波数空間のハミルトニアンが
:math:`H(\vec{k}) = \sum_{\vec{R}} H(\vec{R})\,e^{+i\vec{k}\cdot\vec{R}}`\ であることを表します。

キー\ ``uhfk_cellshape``\ 、\ ``uhfk_subshape``\ 、\ ``uhfk_spin_orbital``\ には、計算に使った\ ``CellShape``\ 、\ ``SubShape``\ 、\ ``enable_spin_orbital``\ が記録されます。UHFk（\ ``initial``\ ）と RPA（\ ``green_init``\ ）は、\ ``CellShape``\ または\ ``enable_spin_orbital``\ が異なるファイルを拒否します。副格子を使わずに以前の版で出力したファイルにはこれらのキーがなく、この確認をせずに読み込みます。
副格子を使わずに出力したファイルは、UHFk ではどの\ ``SubShape``\ でも読み込めますが、RPA では\ ``SubShape``\ を指定しない計算でのみ読み込めます。

出力ファイルは、``file.input``\ セクションの\ ``initial``\ で指定するグリーン関数の初期データとして使用できます。

副格子を指定している場合は、上記に加えて、副格子を単位としたグリーン関数の値がキー\ ``green_sublattice``\ にバインドされます。並進ベクトルおよび軌道のインデックスは副格子に読み替えます。
このとき、キー\ ``green_convention``\ に値\ ``green_slot_first``\ がバインドされ、``green``\ キーの折りたたみ符号の規約を記録します。これにより、(例えば RPA の\ ``green_init``\ として再利用する際に)グリーン関数を曖昧さなく折りたたみ戻すことができます。
\ ``SubShape``\ が異なる場合、UHFk はこのファイルを拒否します。RPA は、設定が同じ場合は\ ``green_sublattice``\ を直接読み込み、\ ``SubShape``\ が異なる場合は、状態が元の格子の並進対称性を\ :math:`10^{-3}`\ 以内で保っているときに限り\ ``green``\ を読み込みます。
   
以下、データを読み込む例となります。

.. code-block:: python

    import numpy as np
    data = np.load("green.dat.npz")
    green = data["green"]
