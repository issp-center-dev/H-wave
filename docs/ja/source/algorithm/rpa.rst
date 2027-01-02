.. highlight:: none

.. _algorithm_rpa_sec:

乱雑位相近似法
==========================

乱雑位相近似(RPA)では相互作用のない状態を出発点に、電子相関効果による一体の演算子の揺らぎの応答を検出します。
UHF近似ではあらかじめ初期配置を予想しておく必要があるのに対して、RPA法では2次転移により生じる秩序相を推定することが可能です。
H-waveでは松原振動数を利用したRPA法を実装しており、解析接続によって実験で観測される動的な物理量との比較も行うことが可能です。

.. note::

   RPAソルバーと1回反復のFLEXソルバーについて、どの設定がそれぞれで
   実行可能か、また両者が実行できる場合にどの程度一致するかを、小規模な
   参照入力に対してまとめた対応表があります。この表は日本語版には未収録
   のため、英語版マニュアルの
   `RPA and FLEX: support and equivalence <../../../en/html/algorithm/rpa_flex_equivalence.html>`_
   を参照してください。

以下、アルゴリズムについて掲載します。
H-waveのRPAモードでは以下のHamiltonianを取り扱います。

.. math::
    \begin{aligned}
     {\cal H}&={\cal H}_0+{\cal H}_{\rm int},\\
     {\cal H}_0&=\sum_{i\alpha;j\beta}
      t_{ij}^{\alpha \beta}c_{i\alpha}^{\dagger}
      c_{j\beta}^{\mathstrut},\\
     {\cal H}_{\rm int}&=\frac{1}{2}\sum_{ij}\sum_{\alpha, \alpha', \beta, \beta'}W_{ij}^{\beta\beta',\alpha\alpha'}
      c_{i\alpha}^{\dagger}c_{i\alpha'}c_{j\beta'}^{\dagger}c_{j\beta}
    \end{aligned}

入力の表には、1つの相互作用が2通りの並び順の両方で現れます。オンサイトの
クーロン項であれば、up-down のスロットと down-up のスロットの両方に入ります。
上の和は4つの添字を制限なく走るので、同じ項を2度数えることになり、
:math:`1/2`\ がそれを打ち消します。トランスファーの表も同様に
:math:`t_{\alpha\beta}(R)=t_{\beta\alpha}(-R)^{*}`\ を満たすように与えます。
これも両向きが揃っているということなので、\ :math:`{\cal H}_0`\ に
エルミート共役項を別途書き足す必要はありません。

ここで、以下のフーリエ変換

.. math::
    \begin{aligned}
    c_{i\alpha}
    =\frac{1}{\sqrt{N_L}}\sum_{\bf{k}}
    e^{i \bf{k}\cdot \bf{r}_{i}}c_{\bf{k},\alpha}^{\mathstrut},
    \end{aligned}

を行うと、Hamiltonianは以下のように書き換えられます。

.. note::

   RPA モジュールの実空間係数構築（:math:`R \to k/q`\ 変換）は、すべて
   この\ :math:`e^{+i\bf{k}\cdot\bf{r}}`\ 規約に従います（wannier90 形式の
   符号、UHFk と共通）：
   :math:`\varepsilon({\bf k}) = \sum_{\bf R} t({\bf R})
   e^{+i {\bf k}\cdot{\bf R}}` および :math:`W({\bf q}) =
   \sum_{\bf R} W({\bf R}) e^{+i {\bf q}\cdot{\bf R}}`\ （感受率計算
   内部の畳み込み変換は自己逆な対であり影響を受けません）。1.0.x
   では、非スピン軌道経路が全体で逆符号を使用しており---自己整合的な
   :math:`{\bf k} \to -{\bf k}`\ の再ラベルであり、保存された
   ``chi0q`` / ``chiq``\ は、テンソルが FFT グリッド上で
   :math:`{\bf q} \to -{\bf q}`\ に対して要素毎に偶でない限り、運動量
   ラベルが反転していました---、スピン軌道経路は transfer と相互作用で
   2 つの符号が混在し、``chiq``\ が\ :math:`\chi_0({\bf q})`\ と
   :math:`W(-{\bf q})`\ から解かれていました：
   :math:`W({\bf q}) \neq W(-{\bf q})`\ となる相互作用（方向性ボンド）
   では、旧スピン軌道\ ``chiq``\ は再ラベルではなく誤りです。現行版
   で書かれる運動量空間ファイルは\ ``momentum_convention = "e_plus_ikR"``
   を持ち、ローダは無印の旧ファイルを、内容が\ :math:`{\bf q}`\ 偶
   （両規約が一致する場合）でない限り拒否します。

.. math::
    \begin{aligned}
     {\cal H}&=\sum_{{\bf k}\alpha\beta}
     \varepsilon_{\alpha\beta}({\bf k})c_{{\bf k}\alpha}^{\dagger}
     c_{{\bf k}\beta}^{\mathstrut} \nonumber\\
    &+\frac{1}{2N_L}\sum_{{\bf k} {\bf k}'{\bf q}}\sum_{\alpha\beta\alpha'\beta'}
     W^{\beta\beta',\alpha\alpha'}_{{\bf q}}
     c_{{\bf k}+{\bf q},\alpha}^{\dagger}
      c_{{\bf k},\alpha'}^{\mathstrut}
      c_{{\bf k}'-{\bf q},\beta'}^{\dagger}
      c_{{\bf k}',\beta}^{\mathstrut}
    \end{aligned}

RPAでは\ :math:`{\cal H}_0`\ に対して、電子間相互作用を介した密度揺らぎの効果を考慮します。
具体的には、\ :math:`{\cal H}_0`\ が対角化されるような軌道・スピンの混成基底を用いると、相互作用の項は厳密な基底変換により以下のように書けます。

.. math::
    \begin{aligned}
    &W^{\beta\beta',\alpha\alpha'}_{\bf{q}}c_{\bf{k}+\bf{q},\alpha}^{\dagger}c_{\bf{k},\alpha'}^{\mathstrut}
    c_{\bf{k}'-\bf{q},\beta'}^{\dagger} c_{\bf{k}',\beta}^{\mathstrut}\nonumber\\
    &= W^{\beta\beta',\alpha\alpha'}_{\bf{q}}
    \sum_{\gamma_1 \gamma_2 \gamma_1' \gamma_2'}
    (u_{\alpha \gamma_1, \bf{k}+\bf{q}}^* d_{\bf{k}+\bf{q},\gamma_1}^{\dagger}
    u_{\alpha' \gamma_2, \bf{k}} d_{\bf{k},\gamma_2}^{\mathstrut})
    (u_{\beta' \gamma_1', \bf{k}'-\bf{q}}^* d_{\bf{k}'-\bf{q},\gamma_1'}^{\dagger}
    u_{\beta  \gamma_2', \bf{k}'}d_{\bf{k}',\gamma_2'}^{\mathstrut}) .
    \end{aligned}

各双一次形式は2つの独立なバンド添字を持ちます。

ここで、

.. math::
    \begin{aligned}
    c_{\bf{k},\alpha} = \sum_{\gamma} u_{\alpha \gamma, \bf{k}} d_{\bf{k}, \gamma}
    \end{aligned}

であり、\ :math:`d_{\bf{k}, \gamma}`\ は\ :math:`{\cal H}_0`\ を対角化する消滅演算子を表します( :math:`\gamma`\ は固有値のindex)。
このとき、一体の既約グリーン関数は以下のように与えられます。

.. math::
    \begin{aligned}
     G^{(0)\alpha\beta}_{\gamma}({\bf k}, i\epsilon_{n})=
      \frac{u^{\alpha\gamma}({\bf k})u^{*\beta\gamma}({\bf k})}{i\epsilon_{n}-\xi^{\gamma}({\bf k})+\mu}.
    \end{aligned}

完全な一体 Green 関数はこれらのバンド寄与の和

.. math::
    \begin{aligned}
     G^{(0)\alpha\beta}({\bf k}, i\epsilon_{n})
      = \sum_{\gamma=1}^{n_{\rm orb}} G^{(0)\alpha\beta}_{\gamma}({\bf k}, i\epsilon_{n}),
    \end{aligned}

であり、既約感受率はこれから作られる粒子・正孔バブル

.. math::
    \begin{aligned}
     X^{(0)\alpha\alpha', \beta\beta'}({\bf q},i\omega_m)=
      -\frac{T}{N_L}
      \sum_{{\bf k},n}
      G^{(0)\alpha\beta}({\bf k}+{\bf q}, i\omega_m+ i\epsilon_{n})
      G^{(0)\beta'\alpha'}({\bf k}, i\epsilon_{n}),
    \end{aligned}

として与えられます。\ :math:`n`\ の和はすべての松原振動数にわたります。計算で使う有限の格子については、
パラメータ\ ``coeff_tail``\ の説明を参照してください。

ここに含まれる2つのバンド和は独立で、バブルの粒子と正孔は
異なるバンドに乗ることができます。

H-wave は両方の和を保持します。バンド添字は現れた直後に和を取って消えるため、
相互作用は一貫して軌道基底で扱われ、対角化は Green 関数の構成にのみ用いられます。

この既約感受率を用いることで、RPAで得られる感受率が以下のように得られます。

.. math::
    \begin{aligned}
    X^{\alpha\alpha', \beta\beta'}(q)&=
    X^{(0)\alpha\alpha', \beta\beta'}(q) - \sum_{\alpha_1,\alpha_1', \beta_1,\beta_1'}
    X^{(0)\alpha\alpha', \beta_1\beta_1'}(q)
    W^{\alpha_1\alpha_1', \beta_1\beta_1'}_{\bf q}
    X^{\alpha_1 \alpha_1' , \beta \beta'}(q),
    \end{aligned}

ここで、\ :math:`\alpha \alpha'`\ などをまとめて一つのindexにすると行列形式で表すことができ、
最終的には以下のような形式で感受率を得ることができます。

.. math::
    \begin{aligned}
     \hat{X}(q)&=\hat{X}^{(0)}(q)-\hat{X}^{(0)}(q)\hat{W}(q)\hat{X}(q)\nonumber\\
     &=\left[\hat{I}+\hat{X}^{(0)}(q)\hat{W}(q)\right]^{-1}\hat{X}^{(0)}(q).
    \end{aligned}

    
.. note::

   **相互作用が RPA 方程式に入る形について。** バーテックスは添字対の位置
   ではなく、運動量の対応から決まります。

   既約感受率の2つのペアスロットには以下の双一次形式が対応します。

   .. math::
      X^{(0)\alpha\alpha',\beta\beta'}(q) \;\sim\;
      \Big\langle \big(c^{\dagger}_{\alpha'}c^{\mathstrut}_{\alpha}\big)(-q)\;;\;
      \big(c^{\dagger}_{\beta}c^{\mathstrut}_{\beta'}\big)(q)\Big\rangle

   これは上の Green 関数の積 :math:`G^{\alpha\beta}(k+q)
   G^{\beta'\alpha'}(k)` が表すもので、左のペアは\ :math:`-{\bf q}`\ での応答、
   右のペアは\ :math:`+{\bf q}`\ の場です。ハミルトニアンでは
   :math:`W^{\beta\beta',\alpha\alpha'}_{\bf q}`\ が
   :math:`(c^{\dagger}_{\alpha}c^{\mathstrut}_{\alpha'})(+{\bf q})\,
   (c^{\dagger}_{\beta'}c^{\mathstrut}_{\beta})(-{\bf q})`\ に掛かり、
   その\ **第2ペア**\ が\ :math:`+{\bf q}`\ を、\ **第1ペア**\ が
   :math:`-{\bf q}`\ を運びます。したがって連鎖
   :math:`X^{(0)\,\cdot,\beta_1\beta_1'}\,W\,X^{\alpha_1\alpha_1',\cdot}`\ では、
   :math:`X^{(0)}`\ の場の双一次形式
   :math:`c^{\dagger}_{\beta_1}c^{\mathstrut}_{\beta_1'}`\ には\ :math:`W`\ の
   第2ペア（\ :math:`\alpha\alpha' = \beta_1\beta_1'`\ ）が、\ :math:`X`\ の応答の
   双一次形式\ :math:`c^{\dagger}_{\alpha_1'}c^{\mathstrut}_{\alpha_1}`\ には
   第1ペア（\ :math:`\beta\beta' = \alpha_1\alpha_1'`\ ）が対応し、上の頂点
   :math:`W^{\alpha_1\alpha_1',\beta_1\beta_1'}_{\bf q}`\ が得られます。
   行列としては次のように書けます。

   .. math::
      \hat{W}(q)_{(\beta\beta'),(\alpha\alpha')}
      = W^{\alpha\alpha',\,\beta\beta'}_{\bf q}

   これは相互作用テンソルの2つのペアを入れ替えたもので、ペア内の並べ替えは
   行いません。ハミルトニアンの2つの双一次形式を入れ替える（あわせて
   :math:`{\bf q} \to -{\bf q}`\ と付け替える）と恒等式
   :math:`W^{\beta\beta',\alpha\alpha'}_{\bf q} =
   W^{\alpha'\alpha,\beta'\beta}_{-{\bf q}}`\ が得られるので、同じ頂点は
   :math:`W^{\beta_1'\beta_1,\alpha_1'\alpha_1}_{-{\bf q}}`\ （ペアの位置は
   そのままで各ペア内を並べ替え、\ :math:`-{\bf q}`\ で評価したもの）とも
   書けます。ソルバーが組み立てるのはこの形です。上の式で第1の形を用いるのは、
   そこでは運動量の対応が明示的になるからです。ソルバーが第2の形を用いるのは、
   フーリエ変換した相互作用テーブルからペアごとに読み取れるからです。

   **訂正（issue #232）。** このページの以前の版と手法論文
   （arXiv:2308.00324）の Eq. (20) は、代わりにペアを位置で割り当てて
   いました。このページは頂点を
   :math:`W^{\beta_1'\beta_1,\alpha_1'\alpha_1}_{\bf q}`\ （上の並べ替えた形を
   :math:`+{\bf q}`\ で評価したもの）と書いていました。論文（その Eq. (16) は
   :math:`+{\bf q}`\ のペアを先に置きます）は、Eq. (16) と Eq. (19) からは
   :math:`W^{\beta_1\beta_1',\alpha_1'\alpha_1}_{\bf q}`\ が得られるところを
   :math:`W^{\alpha_1\alpha_1',\beta_1'\beta_1}_{\bf q}`\ と書いていました
   （掲載された成分は正しい成分のエルミート共役です。同論文 Eq. (21) の下の
   行列表記\ :math:`[\boldsymbol{W}(q)]^{ab} = W^{ba}_{\bf q}`\ は Eq. (20) と
   整合しています）。実数の結合では、どちらも\ :math:`+{\bf q}`\ の代わりに
   :math:`-{\bf q}`\ の相互作用を使うことに相当し、相互作用ファイルの
   オフサイト行\ :math:`(R, a, b)`\ を、トランスファーの行\ :math:`(R, a, b)`\ が
   作用するボンドとは逆向きのボンドに置いてしまいます。修正前のリリースは
   この形を実装していたため、\ :math:`R \to -R`\ について対称でないオフサイト
   相互作用を全て誤ったボンドに置いていました（\ :ref:`相互作用指定ファイルの注意書き
   <rpa_interaction_orientation>`\ を参照）。
   :math:`X_{ab}(R) = X_{ab}(-R)`\ を満たすテーブル（オンサイト相互作用、
   実数の1軌道のボンド、鏡映対称な多軌道のボンド）では2つの形は一致します。

   並べ替えた形において、ペア内の並べ替えは密度型（ペア対角）成分に対しては
   恒等変換であり、より一般に実数のエルミート閉じた宣言に対しても値が
   変わりません（転置先のスロットが同じ値を持つため）。効いてくるのは
   **複素の** ペア交差型相互作用、すなわち複素のエルミート閉じた\ ``PairHop``\ の
   場合だけで、並べ替えを省くと複素共役なハミルトニアンに対する感受率が
   得られてしまいます。transverse (ladder) の組み立てはこの変換を通しません。
   こちらは相互作用テンソル自身を組み替えるため、ハミルトニアン規約のまま
   受け取ります。保存される\ ``chiq``/``chi0q``\ と相互作用ファイルの規約は、
   それぞれの節に記載のとおりで変わりません。

上記の実装では、軌道とスピンを統一した一般化軌道として取り扱いました。計算の実行に必要な配列のうち、 感受率( :math:`X^{(0)\alpha\alpha', \beta\beta'}({\bf q},i\omega_m), X^{\alpha\alpha', \beta\beta'}({\bf q},i\omega_m)` )が一番大きなサイズの多次元配列となり、そのサイズは\ :math:`N_{\rm orb}^4 N_{\rm spin}^4 N_k N_{\omega}`\ で与えられ、サイズが大きくなるとメモリコスト、計算量が増大します。以下で説明するように、軌道とスピンを分離することで感受率の多次元配列のサイズを減らすことができます。
H-waveのRPAモードで取り扱う二体相互作用では、軌道とスピンを分離することで、

.. math::
    \begin{aligned}
    & W^{\beta\sigma_1\sigma_1',\alpha\sigma\sigma'}_{\bf{q}}c_{\bf{k}+\bf{q},\alpha \sigma}^{\dagger}c_{\bf{k},\alpha \sigma'}^{\mathstrut}
    c_{\bf{k}'-\bf{q},\beta\sigma_1'}^{\dagger} c_{\bf{k}',\beta\sigma_1}^{\mathstrut}    \end{aligned}

と書けます。軌道に対しては同一の軌道での散乱となるため、既約感受率は

.. math::
    \begin{aligned}
     X^{(0)\alpha, \beta}_{\sigma\sigma'\sigma_1\sigma_1'}({\bf q},i\omega_m)=
      -\frac{T}{N_L}
      \sum_{{\bf k},n}
      G^{(0)\alpha\beta}_{\sigma\sigma_1'}({\bf k}+{\bf q}, i\omega_m+ i\epsilon_{n})
      G^{(0)\beta\alpha}_{\sigma_1\sigma'}({\bf k}, i\epsilon_{n}),
    \end{aligned}

となり、\ :math:`N_{\rm orb}^2 N_{\rm spin}^4 N_k N_{\omega}`\ にサイズを抑えることができます。このとき、RPAで得られる感受率は

.. math::
    \begin{aligned}
    X^{\alpha, \beta}_{\sigma\sigma'\sigma_1\sigma_1'}(q)&=
    X^{(0)\alpha, \beta}_{\sigma\sigma'\sigma_1\sigma_1'}(q)
    - \sum_{\alpha_2,\alpha_3}
      \sum_{\sigma_2\sigma_2'\sigma_3\sigma_3'}
    X^{(0)\alpha, \alpha_2}_{\sigma\sigma'\sigma_2\sigma_2'}(q)
    W^{\alpha_3\sigma_3\sigma_3', \alpha_2\sigma_2'\sigma_2}_{\bf q}
    X^{\alpha_3, \beta}_{\sigma_3\sigma_3',\sigma_1\sigma_1'}(q),
    \end{aligned}

となります。一般化軌道の場合と同様に、この頂点は\ :math:`X^{(0)}`\ の場の双一次形式
:math:`c^{\dagger}_{\alpha_2\sigma_2'}c^{\mathstrut}_{\alpha_2\sigma_2}`\ （\ :math:`+{\bf q}`\ ）を相互作用の第2ペアに、
:math:`X`\ の応答の双一次形式
:math:`c^{\dagger}_{\alpha_3\sigma_3'}c^{\mathstrut}_{\alpha_3\sigma_3}`\ （\ :math:`-{\bf q}`\ ）を第1ペアに対応させたものです
（issue #232。以前の版では\ :math:`W^{\alpha_2,\alpha_3}_{\sigma_2'\sigma_2,\sigma_3'\sigma_3}({\bf q})`\ と書いており、
2つのペアの役割が逆でした）。
\ :math:`\alpha\sigma\sigma'`\ を一つのindexとみなせば、行列形式にすることができ、一般化軌道の場合と同様に、

.. math::
    \begin{aligned}
     \hat{X}(q)&=\hat{X}^{(0)}(q)-\hat{X}^{(0)}(q)\hat{W}(q)\hat{X}(q)\nonumber\\
     &=\left[\hat{I}+\hat{X}^{(0)}(q)\hat{W}(q)\right]^{-1}\hat{X}^{(0)}(q).
    \end{aligned}

と書けることがわかります。以上が一般的なRPAの定式化になります。

なお、より高次な相関効果を考慮する手法としてvertex補正の考慮などがあります。詳細については、例えばこちらの文献 [1]_ を参考にしてください。

セクター構造とブロック分解
*****************************

感受率が複数のブロックに分解できる場合、RPA 方程式は各ブロックで独立に解くことが
でき、計算コストを大幅に削減できます。

:math:`{\cal H}_0`\ が保存量\ :math:`Q`\ を持つ場合、Green 関数はそれについて
ブロック対角になり、感受率も同じラベルでブロックに分かれます。ここで相関関数の
各辺のラベルとは、その双一次形式が与える\ :math:`Q`\ の変化\ :math:`\Delta Q`\ の
ことで、左辺は\ :math:`A^{\dagger}`\ と読み\ :math:`A`\ のラベルを付けます。この規約
のもとで選択則は\ :math:`\Delta Q_{\rm L} = \Delta Q_{\rm R}`\ となります。
スピンが典型例で、
:math:`[{\cal H}_0, S_z]=0`\ なら密度（\ :math:`\Delta S_z=0`\ ）とスピン反転
（\ :math:`\Delta S_z=\pm 1`\ ）のチャネルが厳密に分離されます。これが縦型（ring）と
横型（ladder）を別々に解ける根拠です。ブロックごとに解くことは近似ではなく、
全体を解いた結果と一致します。

ただしこの分解が成り立つには、 **相互作用も同じ量を保存している** 必要があります。
:math:`X^{(0)}`\ がブロック対角でも\ :math:`\hat{W}`\ がそうでなければ、積
:math:`\hat{X}^{(0)}\hat{W}`\ もその逆行列もブロック対角ではなく、相互作用の
2次以降でセクターが混ざります。スピン軌道相互作用は\ :math:`S_z`\ を保存させないため
:math:`X^{(0)}`\ 自体に混合を持ち込み、\ ``PairLift``\ は\ :math:`{\cal H}_0`\ が
:math:`S_z`\ を保存していても相互作用の側で保存を破ります。

このため H-wave はブロック構造を仮定せず、相互作用行列と裸の感受率の **両方** の
接続性から数値的に検出します。

1. 各添字対について、いずれかの運動量で相互作用が非ゼロか、またはいずれかの
   運動量・振動数で裸の感受率が非ゼロかを調べる。
2. どちらかの向きに非ゼロの要素があれば、その添字対を結ぶ。相互作用が小さくても
   感受率が大きければ寄与は無視できず、その逆も同様である。
3. ラベル伝播（union-findアルゴリズム）により連結成分を求める。

行列が\ :math:`m`\ 個のブロック（サイズ\ :math:`n_1, n_2, \ldots, n_m`\ ）に
分解される場合、RPA方程式の計算コストは
:math:`O(N^3)`\ から
:math:`O(n_1^3 + n_2^3 + \cdots + n_m^3)`\ に削減されます。
ここで\ :math:`N = n_1 + n_2 + \cdots + n_m`\ です。

対角化前の一体ハミルトニアンを軌道のブロックに分けるときも、同じ判定
（厳密にゼロかどうか）を用います。一方、スピンの添字を持つバンド
（\ ``trans_mod``\ 、\ ``green_init``\ 、またはスピンに依存する\ ``Transfer``\ ）の
スピン構造は、温度を基準に判定します。スピンを混合する要素がすべて
:math:`10^{-8}\,T`\ 以下なら上下スピンを分離し、さらに対角ブロックの差も
:math:`10^{-8}\,T`\ 以下なら一方のブロックを両スピンに用います。このため結果は、
バンドと化学ポテンシャルに共通のエネルギー原点のずれにも、エネルギーの単位にも
依存しません。これより大きいスピン依存性は保持し、\ ``chi0q``\ はスピンのブロックを
持つ形で保存されます。その大きさが\ :math:`10^{-4}\,T`\ 未満の場合は、UHFk 計算の
収束残差である可能性が高いため、警告を出します。UHFk 計算をさらに収束させるか
（\ ``EPS``\ を大きくする）、スピン対称な初期状態から始めてください。スピン軌道
モードを使わない FLEX も、\ ``trans_mod``\ と\ ``green_init``\ のバンドには同じ判定を
用います。\ ``calc_scheme = "general"``\ はスピンに依存しないバンドのみに対応し、
\ ``"reduced"``\ はスピンを混合するバンドを拒否します。スピンに依存する\ ``Transfer``\ の
FLEX での扱いは、この入力ファイルの説明を参照してください。
\ ``flex_hartree_fock = true``\ では\ ``trans_mod``\ と\ ``green_init``\ は計算の
出発点としてのみ使われ、別の、より厳しい基準で確認されます。
スピンの添字を持たない\ ``Transfer``\ に\ ``Extern``\ 磁場を加えた場合は、常に
上下スピンを別々に扱います。


横感受率（はしごダイアグラム）
*******************************************

標準的な（リングダイアグラム）RPA感受率に加えて、
H-waveは横感受率\ :math:`\chi_{+-}(\mathbf{q})`\ を計算できます。
これはスピン反転相関を記述します。\ :math:`S^{\pm}`\ の記法は曖昧さを伴うため、
双一次形式そのもので書くと、格納される配列は

.. math::

   \chi_{+-,\alpha\gamma;\beta\delta}(\mathbf{q}) =
   \Big\langle \big(c^{\dagger}_{\gamma\downarrow}
   c^{\mathstrut}_{\alpha\uparrow}\big)(-\mathbf{q}) \;;\;
   \big(c^{\dagger}_{\beta\uparrow}
   c^{\mathstrut}_{\delta\downarrow}\big)(\mathbf{q}) \Big\rangle

であり、添字対の規約は縦感受率と同じです。

.. _rpa_which_array:

どの配列がどのチャネルを保持するか
------------------------------------------

:math:`\chi_{+-}`\ は専用の配列\ ``chiq_pm``\ に出力され、これが作られるのは
``calc_type = "ring+ladder"``\ （``calc_scheme = "general"``\ が必要）の
ときだけです。配列\ ``chiq``\ は常に縦方向（ring）の結果です。

そもそも\ ``chiq``\ がそのようなスロットを持つかどうかはスキームによります。
``calc_scheme = "general"``\ では各々がスピンを担う対を添字とするため、対が
スピン非対角となるスロットを常に持ちます。\ ``"reduced"``\ は密度対の成分のみを
格納するため、そのようなスロットはそもそも存在しません。

**これらのスロットの中身は、一体項の与え方で決まります。** 一体項の入力が
スピンの添字を持たない場合、これらは **計算されず、恒等的にゼロです** 。
バブルはスピンフリーあるいはスピン対角なバブルの膨張で得られ、同スピンの
スロットしか作られません。\ ``Extern``\ 磁場、\ ``trans_mod``\ 、\ ``green_init``\ が
上下スピンを分裂させる場合も同じです。感受率配列のゼロは計算結果として
読めてしまいますが、ここでは不在を意味します。2軌道のオンサイト模型では、
縦方向のスロットが\ :math:`\max|\chi| = 1.53`\ に達する一方、対がスピン非対角な
スロットはすべて厳密に\ :math:`0`\ です。

一体項をスピンの添字付きで与えた場合（\ ``enable_spin_orbital``\ 、または
スピンを区別する 9 列形式の\ ``Transfer``\ ファイル）は、ハミルトニアンが実際に
スピンを混ぜるかどうかによらず、これらのスロットを計算します。このため
``chiq``\ は、スピン軌道相互作用をゼロにする極限で連続です。（1.x と 2.0 の
開発版では、ハミルトニアンがスピンフリーあるいはスピン対角と判定されると
ゼロのままでした。）足し上げには\ ``spinful_vertex_exchange``\ の項で説明する
バーテックスを使います。次の2点に注意してください。

- ``chi0q_init``\ でスピン対角なバンドのバブルを与えた場合、これらのスロットに
  必要な上向きと下向きの Green 関数の積はファイルに含まれていません。スロットは
  ゼロのままとなり、警告が出力されます（\ ``ring+ladder``\ ではこのファイルは拒否されます）。
- スピンを混ぜるハミルトニアンは、スピンの添字を持たない計算の\ ``trans_mod``\ や
  ``green_init``\ から来た場合も含めて、常に全成分を計算します。

その場合でも、横感受率として使う配列は\ ``chiq_pm``\ です。スピンを保存する
バンドでは、\ ``chiq``\ の\ :math:`(\uparrow\downarrow,\uparrow\downarrow)`\ の
スロットは、既定の\ ``spinful_vertex_exchange = true``\ のもとで、\ ``PairLift``\ が
ない限り\ ``chiq_pm``\ と一致します。
``PairLift``\ は\ :math:`\uparrow\downarrow`\ の対と\ :math:`\downarrow\uparrow`\ の対を
結びます。\ ``chiq``\ はこの結合を含みますが、\ ``chiq_pm``\ を作る独立なラダーは
含みません。

ラダーを加えても縦方向の答えは変わりません。同一の入力に対して\ ``"ring"``\ と
``"ring+ladder"``\ の\ ``chiq``\ はビット単位で一致し、``"ring+ladder"``\ が
加えるのは別配列の\ ``chiq_pm``\ です。したがって\ ``calc_type``\ の選択は、
横方向チャネルを計算するかどうかの選択であって、縦方向についての近似の
選択ではありません。

.. note::

   SU(2) 対称な常磁性状態では、横方向の応答は対称性から縦方向の結果に
   帰着します（\ :math:`\chi_{+-} = 2\chi_{zz}`\ ）。ここで\ :math:`\chi_{zz}`
   は縦方向の結果から

   .. math::

      \chi_{zz} = \frac{1}{4}\sum_{\sigma\sigma'}\sigma\sigma'\,
      \chi^{\sigma\sigma'} ,\qquad \sigma,\sigma' = \pm 1

   として作ります（\ :math:`\chi^{\sigma\sigma'}`\ は対がスピン対角な
   スロット）。スピン非対角スロットから読むのではありません（一体項が
   スピンの添字を持たない場合、それらは空です）。
   対称性が成り立つ範囲では、これは\ ``chiq_pm``\ を浮動小数点の丸め誤差の範囲で
   再現するため（下記の入力での実測：要素ごとの **絶対** 差の最大が
   :math:`2.2\times 10^{-16}`\ 、これに対し\ :math:`\chi_{+-}`\ のピークは
   :math:`1.4`\ ）、この目的にラダーは不要です。

   SU(2) が破れた途端にこの関係は成り立たず、しかも小さなパラメータで
   制御されません。ずれは見積もって許容できる補正ではありません。
   1軌道正方格子（\ :math:`U = 4`\ 、\ :math:`4\times 4`\ 、
   :math:`N_{\rm mat} = 64`\ ）に\ ``coeff_extern = 0.35``\ ---2つのスピンの
   間の分裂は\ :math:`0.7`\ ---を加えると、静的な推定値は\ ``chiq_pm``\ から
   ピーク波数において\ :math:`T = 0.5`\ で\ :math:`+2\%`\ 、\ :math:`T = 1.0`\ で
   :math:`-4\%`\ 、\ :math:`T = 0.3`\ で\ :math:`-25\%`\ 、\ :math:`T = 0.2`\ で
   :math:`-37\%`\ ずれます。符号は両方向に振れ、温度を下げるほど大きくなり、
   :math:`{\bf q} = 0`\ かつ\ :math:`T = 0.2`\ では 2 倍以上外れます。さらに
   :math:`T = 0.3`\ では推定値の最大値が真の最大値と異なる波数に現れるため、
   ピーク位置さえ信用できません。磁場、磁気秩序変数、スピン軌道相互作用が
   ある場合、横方向チャネルは計算する必要があります。

.. admonition:: 上記の数値の再現方法
   :class: note

   いずれの計算も\ ``calc_scheme = "general"``\ 、\ ``mu = 0.0``\ 、
   ``CellShape = [4, 4, 1]``\ 、\ ``SubShape = [1, 1, 1]``\ 、\ ``Nmat = 64``
   を用い、他は同一の入力に対して\ ``calc_type = "ring"``\ と
   ``calc_type = "ring+ladder"``\ を比較します。

   2軌道の数値は\ ``tests/rpa/input_2orb``\ （\ ``geom.dat``\ 、
   ``transfer.dat``\ 、\ ``coulombintra.dat``\ ）を\ :math:`T = 0.5`\ で用います。
   ``CoulombIntra``\ のみとしてください。オフサイトの\ ``CoulombInter``\ は
   ``calc_type = "ring+ladder"``\ では拒否されます。磁場下の数値は
   ``tests/rpa/input``\ （\ ``geom.dat``\ 、\ ``transfer.dat``\ 、
   ``coulombintra.dat``\ 、\ ``extern.dat``\ ）を\ ``coeff_extern = 0.35``
   で用います。

   デフォルトの出力は静的な応答だけを含みます。\ ``matsubara_frequency = "all"``\ の場合、
   静的な応答は松原添字\ :math:`N_{\rm mat}/2 = 32`\ で読みます。添字
   :math:`0`\ ではありません。周波数軸は
   :math:`\omega_n = (2n - N_{\rm mat})\pi/\beta`\ であり、添字\ :math:`0`\ は
   最も負の周波数だからです。百分率は\ :math:`\chi_{+-}`\ 自身がピークを取る
   波数で評価した
   :math:`(\chi^{\rm inferred} - \chi_{+-})/\chi_{+-}`\ です。

横方向の裸感受率は

.. math::

   X^{(0)}_{+-,\alpha\gamma;\beta\delta}(\mathbf{q}, i\omega_m)
   = -\frac{T}{N_L} \sum_{\mathbf{k},n}
     G^{(0)}_{\alpha\beta,\uparrow}(\mathbf{k}+\mathbf{q}, i\omega_m + i\epsilon_{n})\,
     G^{(0)}_{\delta\gamma,\downarrow}(\mathbf{k}, i\epsilon_{n})

横方向の頂点\ :math:`W_{+-}`\ は、
縦チャネルのハートリー（フォック交換）頂点の交差から得られます:

.. math::

   W_{+-} = W^{\rm spin-flip} - \left[W^{\rm cross-spin}\right]^{\rm crossed}

このバーテックスの組み立てに入る相互作用テンソルは **ハミルトニアン規約** の
ままです。ring の求解が適用する添字対の変換（前節の注記を参照）をここに適用しては
いけません。上の crossing がテンソル自身を組み替えるためです。厳密な置換は
``_assemble_transverse_vertex``\ の実装が定義します。

横方向の頂点は、相互作用テンソルの異スピンブロックとスピン反転ブロックのみ
から構成されます。同スピンブロックは寄与しません。同スピン相互作用は横方向
ループの上向き伝播関数と下向き伝播関数を結べないため、自己エネルギーは生じ
ますが頂点は生じません。

軌道ペアは2つの宣言の平均で対称化されます。相互作用ファイルでは同一の演算子
を2通りに書けるためです （\ :math:`n_a n_b = n_b n_a`\ 、Exchange では
:math:`X_{ab} = X_{ba}`\ ）。これは UHFk が用いている規約と同じです。平均を取る
相手は相互作用型ごと（同値には、その型が占めるスロット族ごと）に異なります。密度-密度型と Exchange は単純な転置との平均、
PairHop は共役転置との平均です。PairHop の2つの宣言は同一係数ではなくエルミート
共役の組 （\ :math:`P_{ba} = P_{ab}^{*}`\ ）だからです。したがって複素エルミート
閉じの Exchange の物理的結合\ :math:`(J_{01} + J_{10})/2`\ は実数になり、複素
エルミート閉じの PairHop は完全な複素値を保ちます。

:math:`W_{+-}`\ は軌道ペアを添字とする行列であり、各相互作用は自分が占める
スロットにのみ寄与します。頂点が使うのは相互作用テンソルの **異スピンブロック**
（:math:`\uparrow\uparrow\downarrow\downarrow`\ と
:math:`\downarrow\downarrow\uparrow\uparrow`\ ）と **スピン反転ブロック**
（:math:`\uparrow\downarrow\uparrow\downarrow`\ と
:math:`\downarrow\uparrow\downarrow\uparrow`\ ）の2つだけです。
同スピンブロックは寄与しません。同スピン相互作用は横型ループの上向き伝播関数と
下向き伝播関数を結べないため、自己エネルギーは生じても頂点は生じないからです。

オンサイト相互作用が与える成分は以下のとおりです。

.. list-table::
   :header-rows: 1
   :widths: 22 30 26

   * - 相互作用
     - 占めるブロック
     - :math:`W_{+-}`\ の成分
   * - ``CoulombIntra`` :math:`U`
     - 異スピン
     - :math:`-U`
   * - ``CoulombInter`` :math:`V`
     - 異スピンと同スピン（後者は不使用）
     - :math:`-V`
   * - ``Ising`` :math:`I`
     - 同上
     - :math:`+I`
   * - ``PairHop`` :math:`J`
     - 異スピン
     - :math:`-J`
   * - ``Exchange`` :math:`J`
     - スピン反転
     - :math:`-(J + J^{\rm T})/2`
   * - ``Hund`` :math:`J`
     - 同スピンのみ
     - :math:`0`
   * - ``PairLift`` :math:`J`
     - 二重スピン反転（\ :math:`W_{+-}`\ では不使用 ）
     - :math:`0`

``Hund``\ と\ ``PairLift``\ がゼロになるのは値が小さいからではなく、
頂点が使う2つのブロックの外に成分があるためです。

``Ising``\ の規格化について：wannier90 形式の k 空間ソルバーはすべてこの規格化で
Ising ファイルを読みます。UHFk の因子 1/4 の不一致はバージョン 2.0 で
解消済みです。別系統の実空間 UHFr リーダーは\ :math:`S^z`\ 規約を保持します。

.. note::

   これらの値は、横方向チャネルを厳密対角化と照合する前に公開されていた値とは
   異なります。従来の記載は7種のうち4種が誤りで、1種が欠落していました。
   ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``\ 、\ ``Exchange``\ を含む計算で得られた
   横方向帯磁率は再計算してください。影響を受けるのは\ ``chiq_pm``\ のみで、
   ``chiq``\ 、自己エネルギー、Eliashberg 頂点には波及しません。

``calc_type = "ring+ladder"``\ では、縦方向の計算より前に、 **組み立てられた
横方向頂点が** （副格子で折り畳んだ格子上で）\ :math:`q` **に依存しないこと**
を相対許容値\ :math:`10^{-10}`\ で検証し、満たさない入力を拒否します。横方向の
ペア\ :math:`c^\dagger_{i a \uparrow} c_{j b \downarrow}`\ はオフサイト項に
対して非局所となり、その頂点は\ :math:`q`\ のみの関数では表現できないためです。
実際にはオフサイトの\ ``CoulombInter``\ 、\ ``Ising``\ 、\ ``Exchange``\ が拒否され、
オフサイトの\ ``Hund``\ と\ ``PairLift``\ は横方向頂点が消えるため受理されます。
なお、互いに打ち消し合う・値が食い違う宣言の組は、より早い読み込み時に
拒否されます（バージョン 2.0 以降: 宣言ファイルはエルミート共役で閉じている必要が
あります）。また、この\ :math:`q`\ 非依存性検査が対象とする相互作用の種類に
ついては、\ ``SubShape``\ による折り畳みでスーパーセル内に収まるサイト間ペアは
セル内軌道ペアとなり、表現可能として受理されます。ただし\ ``PairHop``\ は例外で、
その局所性は元の（折り畳み前の）宣言で判定されます。そのため、オフサイトの
``PairHop``\ は\ ``SubShape``\ による折り畳みでセル内軌道ペアになる場合でも
破棄され、ボンド分解横方向チャネルでは拒否されます（下記の警告を参照）。
縦方向（\ ``ring``\ ）チャネルは影響を受けません。

.. warning::

   オフサイトの\ ``PairHop``\ は **表現されません** 。これは未実装ではなく
   **恒久的な制限** です。オフサイトの\ ``PairHop``\ の横方向寄与は、横方向
   チャネルが扱う粒子・正孔チャネル空間
   :math:`c^\dagger_{i a \uparrow} c_{j b \downarrow}`\ の外にある
   ペアホッピング型の双線形であり、表現するには双線形基底の拡張が必要だから
   です。通常の計算では、これらのエントリは相互作用の読み込み時にこの検査より
   前に破棄されるため、拒否も反映もされません（破棄した宣言を列挙する警告が
   ログに出力されます）。通常の RPA 計算でオフサイトの\ ``PairHop``\ に依存
   しないでください。その縦（スピン・電荷）成分はボンド分解した縦チャネル
   （\ ``longitudinal_bond_channels = true``\ ）で表現されます。実験的なボンド分解横方向チャネル
   （\ ``transverse_bond_channels = true``\ ）では、オフサイトの
   ``PairHop``\ の宣言は代わりに **エラーとして拒否** されます。これは、
   不完全な横方向の結果が黙って生成されることを防ぐためです。オンサイトの
   ``PairHop``\ はいずれの場合も完全にサポートされます。
   また、対角（同一軌道）の PairHop は密度項
   :math:`2P\, n_\uparrow n_\downarrow`\ を意味しますが、読み込み時の係数は
   :math:`2P`\ ではなく\ :math:`P`\ として（縦・横チャネルで一貫して）
   扱われます。この縮退エントリの検証は別途追跡されています。

スピンを本当に混合する（genuinely spin-mixing）スピン軌道ハミルトニアンを
除く全てのモード（スピンなし、スピン対角、および\ :math:`S_z`\ を保存する
スピン軌道の場合）では、横方向のRPA感受率は上記の自己完結した頂点
:math:`W_{+-}`\ から

.. math::

   \hat{X}_{+-}(\mathbf{q})
   = \left[\hat{I} + \hat{X}^{(0)}_{+-}(\mathbf{q})\, \hat{W}_{+-}\right]^{-1}
     \hat{X}^{(0)}_{+-}(\mathbf{q})

として得られます。本当にスピンを混合するスピン軌道の場合は扱いが異なります。
下の注を参照してください。

横チャネルの計算を有効にするには、入力TOMLファイルで
``calc_type = "ring+ladder"``\ と設定します。
これには\ ``general``\ 計算スキームが必要です（自動選択されます）。

.. note::

   スピン軌道モードでハミルトニアンが本当にスピンを混合する場合
   （スピン軌道相互作用など）、上記の式は適用されません。代わりに、
   縦チャネルのスピンフル求解と同じ反対称化された頂点（direct 相互作用
   ＋オンサイトの exchange クロス項。設定リファレンスの
   ``spinful_vertex_exchange``\ を参照）で全スピン軌道空間をドレスし、
   そのうえで\ :math:`\chi_{+-}(\mathbf{q})`\ をドレスされたテンソルの
   スピン反転ブロックとして抽出します。したがってスピン混合のクロス項が
   含まれるのは、この反対称化された頂点のレベルまでであり、厳密では
   ありません。*オフサイト* 相互作用の exchange クロス項は独立な2つの
   フェルミオン運動量に依存するため単一の頂点\ :math:`W(\mathbf{q})`\ では
   表現できず、実装されていません。相互作用の種類のうち、オフサイト宣言が
   このドレッシングに到達しうるのは\ ``Hund``\ と\ ``PairLift``\ のみです
   （他の種類は上述の通りオフサイトでは拒否されるか破棄されます）。その
   ため、これらの横方向への寄与は部分的にしか含まれず、該当する宣言が
   ある場合には警告が出力されます。この抽出は反対称化された縦チャネルの
   求解を再利用するため、``spinful_vertex_exchange = false``
   （ring のみとの互換性のためのスイッチ。設定リファレンスを参照）と
   ``calc_type = "ring+ladder"``\ 、かつ本当にスピンを混合する
   ハミルトニアンという組み合わせは拒否されます。


スピン軌道モード
*****************************

H-wave はスピン軌道モードをサポートしています。このモードでは入力ファイルの
スピン・軌道インデックスがブロック分離ではなくインターリーブされた形で与えられます。
ソルバーは読み込み時に内部のスピンブロック順へ並べ替えており、保存される感受率も
その順序です（\ ``index_convention = "spin_block"``\ として記録されます）。

通常モードでは、複合インデックスは\ :math:`i = s \cdot n_{\rm orb} + a`
（スピンブロック優先）であり、
:math:`s = 0, 1`\ はスピンインデックス、
:math:`a = 0, \ldots, n_{\rm orb}-1`\ は軌道インデックスです。
スピン軌道モードでは、インデックスは\ :math:`i = 2a + s`
（インターリーブ）であり、スピン軌道相互作用を自然に扱えます。

スピン軌道モードは入力TOMLファイルで\ ``enable_spin_orbital = true``
と設定して有効化します。このモードでは:

- ハミルトニアンはスピン保存を仮定せず、
  完全な\ :math:`2n_{\rm orb} \times 2n_{\rm orb}`\ 空間で構成されます。
- 全ての相互作用型（\ ``CoulombIntra``\ 、\ ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Exchange``\ 、
  ``Ising``\ 、\ ``PairLift``\ 、\ ``PairHop``\ ）がサポートされます。\ ``CoulombInter``\ ・
  ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・\ ``PairLift``\ の係数に虚部があると拒否されます
  （複素の\ ``PairHop``\ は受け入れられます）。
- 可能な場合、ブロック分解が自動的に適用されます。
- RPA では\ ``reduced``\ と\ ``general``\ の両計算スキームがスピン軌道系で利用可能です。
  FLEX がスピン軌道モードに対応するのは\ ``flex_hartree_fock = true``\ の
  ``general``\ スキームのみです。\ :ref:`flex_spin_orbital`\ を参照してください。
- 幾何情報ファイル（``geom.dat``\ ）の\ ``Norbit``\ はスピン軌道の総数
  （= 物理軌道数 × 2 = Wannier90 の\ ``num_wann``\ ）を表し、UHFk と同じ規約です。

.. note::

   **移行上の注意（RPA）：** 1.0.x 用に作成した RPA スピン軌道計算の入力には、2 つの修正が
   必要です。\ ``geom.dat``\ の\ ``Norbit``\ はスピン軌道数になったため、2 倍にしてください。
   \ **さらに**\ 、Transfer ファイルの軌道インデックスをスピンブロック順からインターリーブ順に
   番号付けし直してください。後者はプログラムでは検査されません。
   :ref:`RPA スピン軌道入力の移行 <rpa_so_index_migration>`\ を参照してください。

.. _so_migration_note:

.. important::

   **リリース・移行上の注意: スピン軌道モード。** スピン軌道モードでは次のとおりです。

   (1) ``[mode.param] orbital_site``\ は無視されます。異なるサイトの軌道とラベル
       付けされた軌道間の行も含め、すべての R = 0 の行の交換が厳密に
       取り込まれます。\ ``orbital_site``\ とそのような行を併用する入力では、
       SO RPA、SO FLEX、SO hwave_sc の結果が変わります。
   (2) PairHop 以外の係数に虚部があると拒否されます（以前は虚部が黙って畳み込まれて
       いました。複素 Exchange は issue #302 を参照）。
   (3) ``calc_scheme = "general"``\ の RPA の\ ``chiq``\ では、ハミルトニアンが
       スピンを混ぜない場合もスピン反転対のスロットを計算します。以前はゼロでした
       （\ :ref:`rpa_which_array`\ を参照）。スピン軌道モードを使わない 9 列形式の
       ``Transfer``\ でも同じです。
   (4) このバージョンより前に書かれたスピン軌道のアーカイブ（fingerprint version 1
       またはなし）は作り直す必要があります（どのコマンドがどのファイルを書くかは
       :ref:`sc_so_archive_checks`\ を参照）。

   以前の結果を再現するには、該当する行や虚部を取り除くか、非スピン軌道の
   ソルバーを使ってください。

   スピン軌道モードでは\ ``orbital_site``\ の値は使われませんが、空でない、0 以上の整数のリストである必要があります。
   キーが指定されていると、計算ごとに WARNING が 1 回出ます: ``orbital_site is
   ignored in spin-orbital mode; all R=0 rows are treated exactly (see migration
   note)``

.. _rpa_so_offsite:

**スピン軌道 RPA のオフサイトの行。** RPA のリング和のスピンフル頂点は反対称化した
頂点、すなわち直接項にその交換交差を加えたものです。オンサイトの行と、セル内
（\ :math:`\mathbf{R} = 0`\ ）の異なる軌道間の行では、交換交差を厳密に含めます。
オフサイトの行（\ :math:`\mathbf{R} \neq 0`\ ）の交換交差は 2 つのフェルミオン
運動量の両方に依存し、移行運動量\ :math:`\mathbf{q}`\ だけの関数としては書けないため、
オフサイトの行は非スピン軌道の RPA と同じく、直接（Hartree 型）部分
:math:`V(\mathbf{q})`\ だけでリング和に入ります。入力にオフサイトの行があると、
スピン軌道 RPA は 1 回の計算につき 1 回、INFO レベルで次の行を記録します::

   enable_spin_orbital: the off-site rows of <types> enter the spinful RPA vertex through their direct (Hartree-like) part V(q) only; the exchange (crossing) part of these off-site rows is not included in the ring sum. The on-site and in-cell exchange is included. For an exact treatment of the off-site exchange use hwave_sc with [eliashberg] bond_channels = true or FLEX with [mode.param] longitudinal_bond_channels = true.

``<types>``\ は、オフサイトの行がゼロでない相互作用の種類を、並べ替えてコンマで
区切ったリストです。\ ``PairHop``\ はこのリストには挙がりません。この行は FLEX
（スピン軌道モードでは、\ ``longitudinal_bond_channels``\ なしではオフサイトの行を拒否し、
ありではその交換を厳密に扱います。\ :ref:`flex_spin_orbital`\ を参照）と、\ ``hwave_sc``\ が
内部で実行する RPA では記録されません。\ ``hwave_sc``\ のボンド経路は、ボンドの
バブルを裸のバンドから、または\ ``[eliashberg] bond_green``\ で指定したボンドチャネル付きの
スピン軌道 FLEX の\ ``green.npz``\ から作ります（\ :ref:`sc_so_bond_green`\ を参照）。
動的なボンド経路は、\ ``chi0q_mode = "flex"``\ では、代わりにその FLEX の
ボンドアーカイブを読みます（\ :ref:`sc_so_bond_dynamic`\ を参照）。


.. _flex_second_order_kernel:

一般 FLEX 経路の2次
------------------------------------------

``mode = "FLEX"``\ ・\ ``calc_scheme = "general"``\ では、ゆらぎ
自己エネルギーは有効相互作用

.. math::

   V_{\rm eff}(\mathbf{q}, i\nu)
   = \tfrac{3}{2}\hat{U}^s \left[\chi_s - \bar\chi\right] \hat{U}^s
   + \tfrac{1}{2}\hat{U}^c \left[\chi_c - \bar\chi\right] \hat{U}^c
   + W^{(2)}

から構築されます。ここで\ :math:`\bar\chi`\ は裸のバブル、
:math:`\hat{U}^s`\ ・\ :math:`\hat{U}^c`\ は ring のスピン・電荷頂点です。
この形では最初の2項が3次以上の ring 級数であり、理論の2次は全て
:math:`W^{(2)}`\ に含まれます。\ :math:`W^{(2)}`\ は以下で説明する厳密な
局所2次です（\ ``[mode.param]``\ の\ ``flex_second_order = "local"``\ 。
デフォルトであり、受け付けられる唯一の値です。設定ファイルの説明を参照）。
ring は次の段落の対の向きで縮約されます。

自己エネルギーは\ :math:`\Sigma_{mn}(\mathbf{k}, i\omega) = (T/N)
\sum V_{(\mu m),(\nu n)}(\mathbf{q}, i\nu)\, G_{\mu\nu}(\mathbf{k} -
\mathbf{q}, i\omega - i\nu)`\ です。ring の項はバブルの対の並びでの行列積であり、
この和に\ **両方の**\ 対の2つの軌道を入れ替えた向き
:math:`(\mu m) \leftrightarrow (m \mu)`\ で入ります。この向きでは ring の
各次数が\ :math:`\mathrm{Tr}\,(\bar\chi \hat{U})^n`\ の汎関数微分になり、
自己エネルギーは保存近似（Luttinger-Ward 汎関数から導かれる）になります。
厳密な2次\ :math:`W^{(2)}`\ もこの向きです。以前の開発版では3次以上の
ring を入れ替えずに縮約していました（issue #251）。軌道間の相互作用
（CoulombInter、Hund、Exchange、Ising、PairHop）を含む多軌道模型では結果が変わり、
軌道内の相互作用（CoulombIntra）のみの場合は変わりません。ボンド分解チャネル
（\ ``longitudinal_bond_channels``\ ）も各チャネルブロックの中で同じ規則に従います。
（廃止された Takimoto-Hotta-Ueda カーネル（この節の末尾を参照）は以前の向きのまま
であったため、軌道間の相互作用に対しては保存近似ではありませんでした。）

``flex_second_order = "local"``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

一般化した添字\ :math:`p = (\text{サイト}, \text{軌道}, \text{スピン})`
を用いて相互作用を\ :math:`{\cal H}_{\rm int} = \tfrac{1}{2}\sum
V_{pq,rs} c^{\dagger}_p c^{\dagger}_q c_s c_r`\ と書き、反対称化して
:math:`\Gamma_{pq,rs} = V_{pq,rs} - V_{pq,sr}`\ とします。厳密な2次
（スケルトン）自己エネルギーは

.. math::

   \Sigma^{(2)}_{pp'}(\tau) = -\tfrac{1}{2} \sum_{qrs\,q'r's'}
   \Gamma_{pq,rs}\,\Gamma_{r's',p'q'}\;
   G_{rr'}(\tau)\,G_{ss'}(\tau)\,G_{q'q}(-\tau)

です。この和のうち、2本の粒子・正孔線が **1サイト上で閉じる** 図は
移行運動量\ :math:`\mathbf{q}`\ のみに依存する頂点で表現でき、
したがって\ :math:`W^{(2)}`\ が厳密に含みます。

*オンサイト頂点。* 外線のスピンを固定し、3つの内部スピン
:math:`\sigma = (\sigma_s, \sigma_r, \sigma_q)`\ を全て和すると

.. math::

   W^{(2),\,\rm on}(\mathbf{q}, i\nu)
   = \tfrac{1}{2} \sum_{\sigma}
     A^{\sigma}_{\rm on}\; \bar\chi(\mathbf{q}, i\nu)\; B^{\sigma}_{\rm on}

となります。\ :math:`A^{\sigma}_{\rm on}`\ ・
:math:`B^{\sigma}_{\rm on}`\ は2つの頂点に対応するオンサイトの
:math:`\Gamma`\ の切り出しで、\ :math:`\tfrac{1}{2}`\ はスケルトンの
対称因子です。単一バンドの Hubbard 相互作用ではよく知られた
:math:`U^2 \bar\chi`\ に帰着します。

*オフサイト頂点。* 一般経路が受理するオフサイト項は密度項です
（:math:`R \neq 0`\ の\ ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ 。
オフサイトの\ ``PairLift``\ は密度成分を持たず寄与しません）。その
フーリエ変換を\ :math:`v^{\sigma\sigma'}_{\alpha\beta}(\mathbf{q})`\ と
書くと、対応する因子は対基底の密度スロット上にあり

.. math::

   A_v^{\sigma} = B_v^{\sigma} = -\,v(\mathbf{q})

となります。ここで\ :math:`v^{\sigma\sigma'}_{\alpha\beta}(\mathbf{q}) = \sum_R
V^{\sigma\sigma'}_{\alpha\beta}(R)\, e^{i\mathbf{q}\cdot R}`\ は、相互作用
ファイル自身の向き（:math:`\alpha`\ が元のセル）でのフーリエ変換です。密度
スロット上には、ring の頂点と同じく軌道添字を転置し
（:math:`\alpha \leftrightarrow \beta`\ ）、\ :math:`-\mathbf{q}`\ で
（上の注意書き「相互作用が RPA 方程式に入る形について」を参照）
:math:`[A_v^{\sigma}]_{(\alpha\alpha),(\beta\beta)} =
[B_v^{\sigma}]_{(\alpha\alpha),(\beta\beta)} =
-\,v^{\sigma\sigma'}_{\beta\alpha}(-\mathbf{q})`\ として入ります。これは ring の
頂点が使うものと同じ行列で、対基底の密度スロット上の行列（それ以外の
スロットではゼロ）であり、以下で\ :math:`\bar\chi`\ と取る積は
:math:`A^{\sigma}_{\rm on}`\ ・
:math:`B^{\sigma}_{\rm on}`\ の場合と同様、この対空間での行列積です。
したがって2次カーネル全体は

.. math::

   W^{(2)} = W^{(2),\,\rm on} + \sum_{\sigma} \Big[
     A^{\sigma}_{\rm on}\,\bar\chi\,B^{\sigma}_{v}
   + A^{\sigma}_{v}\,\bar\chi\,B^{\sigma}_{\rm on}
   + A^{\sigma}_{v}\,\bar\chi\,B^{\sigma}_{v} \Big]

です。オフサイトを含む3項には係数\ :math:`\tfrac{1}{2}`\ が **付きません** 。
理由は数え上げにあります。上の反対称化された和では、個々の物理的な2次の図が
2回現れます（2つのコピーは\ :math:`r \leftrightarrow s`\ 、
:math:`r' \leftrightarrow s'`\ の付け替えで移り合い、対称因子
:math:`\tfrac{1}{2}`\ がこれを相殺します）。ある頂点が
:math:`\mathbf{q}`\ のみの量で表現できるのは、その内線が外線と同じサイトに
ある場合です。オンサイト頂点では2つのコピーの双方でこれが成り立ちますが、
オフサイト頂点では **交差配置** のときにしか成り立ちません。よって
オフサイト頂点を含む図は2つのコピーのうち高々1つしか残らず、残った側は
重み\ :math:`2 \times \tfrac{1}{2} = 1`\ を担うことになります。

分類は次のとおりです。

.. list-table::
   :header-rows: 1
   :widths: 25 35 12 28

   * - 頂点
     - オフサイト頂点の配置
     - 局所か
     - :math:`W^{(2)}`\ での重み
   * - オンサイト / オンサイト（種類・配置によらず）
     - --
     - はい
     - :math:`\tfrac{1}{2}`
   * - オンサイト（種類によらず）/ オフサイト
     - 全ての混合図：一方のコピーでは必ずオフサイト頂点が交差配置になる
     - はい
     - :math:`1`
   * - オフサイト / オフサイト
     - 直接（バブル）トポロジー
     - はい
     - :math:`1`
   * - オフサイト / オフサイト
     - 交換（交差）トポロジー
     - いいえ
     - :math:`0`\ 。\ ``longitudinal_bond_channels``\ を参照

重みがゼロになる唯一のクラス、すなわち **2つのオフサイト頂点** の交換
スケルトンは、2つのフェルミオン運動量に依存し\ :math:`\mathbf{q}`\ のみでは
表現できません。これは次節のボンド拡張した対基底の上で足し上げられるため、
オフサイト相互作用について2次の完全性が必要な計算では
``longitudinal_bond_channels = true``\ を指定してください。

具体例を2つ挙げます。1軌道でオフサイト\ :math:`V`\ のみの場合、スピン和を
含む直接スケルトンは\ :math:`2 V(\mathbf{q})^2 \bar\chi`\ となります。また
オンサイト\ :math:`U`\ とオフサイト\ :math:`V`\ が同時にある場合には交差項
:math:`2 U V(\mathbf{q}) \bar\chi`\ が生じますが、これは Hartree 部分のみから
作った\ :math:`q`\ 依存頂点には含まれません。

廃止：\ ``flex_second_order = "takimoto"``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

2.0.0 のリリース前の開発版は、一般経路を Takimoto-Hotta-Ueda の形の有効相互作用

.. math::

   V_{\rm eff} = \tfrac{3}{2}\hat{U}^s \chi_s \hat{U}^s
   + \tfrac{1}{2}\hat{U}^c \chi_c \hat{U}^c
   - \tfrac{1}{4}\left(\hat{U}^s + \hat{U}^c\right) \bar\chi
     \left(\hat{U}^s + \hat{U}^c\right)

から構築していました。すなわち\ :math:`W^{(2)} = \tfrac{3}{2}\hat{U}^s
\bar\chi \hat{U}^s + \tfrac{1}{2}\hat{U}^c \bar\chi \hat{U}^c -
\tfrac{1}{4}(\hat{U}^s + \hat{U}^c)\bar\chi(\hat{U}^s + \hat{U}^c)`\ で、
ring は以前の対の向きで縮約されていました。これは単一バンドの Hubbard
相互作用については2次で厳密ですが、その他の項については近似です。この式は
``flex_second_order = "takimoto"``\ として選択できましたが、廃止されました
（issue #253）。現在この値は起動時に拒否され、エラーメッセージは\ ``"local"``\ を
案内します。したがって 2.0.0 のリリース前の開発版の結果を設定で再現することはもはや
できません。再現が必要な場合は、当時のリビジョンを使ってください。

``CoulombIntra``\ のみの単一バンド入力では、それらの開発版と丸め誤差の
範囲で一致し、多軌道のオンサイト相互作用（:math:`U'`\ ・\ ``Hund``\ ・
``Ising``\ ・\ ``Exchange``\ ・\ ``PairHop``\ ・\ ``PairLift``\ ）と
オフサイト相互作用では一般経路の結果が変わります。

.. note::

   ``longitudinal_bond_channels = true``\ では、ボンド分解した有効相互作用の
   チャネル0ブロックも同じカーネルで構築され、単一バンドの
   :math:`U + V`\ 入力では廃止された式とも一致します（ボンド分解チャネルは
   もともと直接\ :math:`V`\ の2次を厳密に含んでいました）。ボンド分解ブロックは、
   軌道間のものも含め全てのボンドで2次まで厳密です（オンサイトとボンドの
   混合ブロックは、ボンド側を転置した軌道対で読みます。issue #192）。

.. _rpa_longitudinal_bond:

ボンド分解した縦方向チャネル（実験的機能）
------------------------------------------------

ring は縦方向（スピン・電荷）チャネルを、移行運動量\ :math:`q`\ のみに
依存する頂点で足し上げます。オフサイト相互作用\ :math:`V_{ab}(R)`\ に
ついて、この頂点は Hartree 部分\ :math:`V_{ab}(q)`\ を含みますが、
交換（Fock）交差は含みません。交換交差の粒子・正孔対は1サイト上では
なくボンド\ :math:`(i, i+R)`\ の上にあり、2つのフェルミオン運動量に
依存するため、\ :math:`q`\ のみでは表現できないからです。
``longitudinal_bond_channels = true``\ （\ ``calc_type = "ring"``\ 、
``calc_scheme = "general"``\ 、スピンフリー系）では、静的な縦方向チャネルを
代わりに Eliashberg のボンドチャネル拡張と同じボンド拡張対基底の上で
足し上げます。対の添字は\ ``(m, l_1, l_2)``\ を走り、\ :math:`m`\ は
ボンドチャネル（オンサイト\ :math:`R = 0`\ と、宣言された全ての
オフサイト変位を\ :math:`R \to -R`\ について閉じたもの）、裸のバブルは
:math:`\Omega = 0`\ における
:math:`\bar\chi_{m l_1 l_2;\, m' l_3 l_4}(q) = -\frac{T}{N}\sum_k
e^{ik\cdot(R_m - R_{m'})} G_{l_1 l_3}(k+q)\, G_{l_4 l_2}(k)`\ 、
頂点は\ :math:`m = m' = 0`\ ブロックに標準の ring の対空間行列を置き、
さらにボンド対角\ :math:`(m, l_1, l_2) = (m', l_3, l_4)`\ （\ :math:`m \neq 0`\ ）
にオフサイト項の交換交差\ :math:`w_t\, \mathrm{Re}\, V^{(t)}_{l_1 l_2}(R_m)`\ を
置いたものです。ここで\ :math:`w_t`\ はオンサイトの交換スロットと同じ
種類ごとの係数（スピン・電荷チャネルについて\ ``CoulombInter``
:math:`(+1, -1)`\ 、\ ``Hund`` :math:`(-1, +1)`\ 、\ ``Ising``
:math:`(+1, -1)`\ 、\ ``Exchange`` :math:`(+1, +1)`\ ）です。相互作用ファイルで宣言された行
:math:`V_{ab}(R)`\ は、\ :math:`R_m = -R`\ のチャネルのスロット
:math:`(m, a, b)`\ に、その逆向きの行\ :math:`V_{ba}(-R)`\ はスロット
:math:`(-m, b, a)`\ に入ります。これは、その交換交差がトランスファーの行
:math:`(R, a, b)`\ のボンドに作用するチャネルです（issue #232。以前の
開発版はこの行を\ :math:`R_m = R`\ のチャネル、すなわち逆向きのボンドに
置いていました）。
ドレスされた
:math:`\chi_s = [1 - \bar\chi S]^{-1}\bar\chi`\ と
:math:`\chi_c = [1 + \bar\chi C]^{-1}\bar\chi`\ 、およびその
:math:`(m = 0, m' = 0)`\ ブロックが\ ``chiq``\ ファイルの
``longitudinal_bond_*``\ キーに書き出されます。ファイル内の配列\ ``chiq``\ は
上書きされず、標準の ring の結果のままです。オフサイト係数が全てゼロなら縮約ブロックは
標準の ring の静的スピン・電荷チャネルと一致し、非零なら交換交差の分だけ
異なります。ボンドブロックはオフサイトの\ ``CoulombInter``\ ・
``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・\ ``PairHop``\ （同一軌道・軌道間ボンド）について
結合の1次まで厳密対角化と照合され、Hartree のみの頂点では同じデータを再現
できないことも確認されています。オフサイトの\ ``Exchange``\ は Hartree
（チャネル0）成分を持たず、縦成分はボンド対角の Fock 交差のみで、スピン反転
成分は横チャネルに属します。オフサイトの\ ``PairHop``\ （\ :math:`J P^\dagger_i P_j`\ ）
も Hartree 成分を持ちません。これはボンド対を、同じ向きで逆スピンのボンド対、
すなわち\ :math:`-R_m`\ のチャネルの軌道を入れ替えたものと結合させ、スピン・電荷の
両チャネルで\ :math:`(m, a, b) \to (-m, b, a)`\ に\ :math:`J e^{-i q\cdot R_m}`\ を
与えます（厳密対角化の応答から成分ごとに読み取ったもの）。

このバージョンの制限: オフサイト係数は実数のみ。副格子折り畳み・\ ``chi0q_init``\ ・
``enable_spin_orbital``\ は非対応。\ ``Nmat``\ は偶数である必要が
あります。\ ``transverse_bond_channels``\ とは併用できず、
``mode = "FLEX"``\ では同じキーが :ref:`flex_bond_hf`\ の自己無撞着な
Hartree-Fock FLEX 版を選択します。各 RPA 分母は全ての\ :math:`q`\ で条件数が検査され、
不安定領域では実行が拒否されます（最小スコアは
``longitudinal_bond_cond_min_s`` / ``_c``\ として出力）。推定ピーク
ホストメモリは高コストな計算の前に\ ``longitudinal_bond_memory_cap_gb``
と照合されます。CPU での推定の対象は、グリーン関数の構築、静的ボンドバブル、ボンド
チャネルのドレッシングです。後の 2 つの間に保持される配列、すなわち全\ ``Nmat``\ 振動数の
グリーン関数とその裾、\ ``matsubara_frequency``\ で残す振動数の\ ``chi0q``\ （スピンの
添字を付けたものと合わせて 2 つ）と ring の\ ``chiq``\ も含みます。\ ``gpu = true``\ では、
グリーン関数とバブルの作業領域は対象外のデバイスメモリにあります。このときの推定の対象は、
``chi0q``\ と\ ``chiq``\ 、ホストで行うドレッシング、および最後にグリーン関数とその裾を
ホストへ書き戻す処理です。ring の計算自体の作業領域は常に含まれず、そちらの方が多くの
メモリを必要とすることがあります。

.. _flex_bond_hf:

Hartree-Fock 繰り込み付きボンド分解 FLEX（実験的機能）
----------------------------------------------------------

``flex_hartree_fock = true``\ （``mode = "FLEX"``\ 、\ ``calc_scheme = "general"``\ 、
スピンフリー系。スピン軌道入力については\ :ref:`flex_spin_orbital`\ を参照）では、FLEX の自己エネルギーは同時に反復される2つの成分の和

.. math::

   \Sigma(k, i\omega_n) = \Sigma_{\rm HF}[G](k) + \Sigma_{\rm fluct}[G](k, i\omega_n)

になります。ここで\ :math:`\Sigma_{\rm HF}[G]`\ は、受理された **全て** の相互作用項
（オンサイト・オフサイト。\ ``PairLift``\ は常磁性密度に対してゼロ）の振動数に依らない
Hartree-Fock 自己エネルギーで、UHFk ソルバーと同じカーネルにより、ドレスドグリーン関数の
等時刻密度行列\ :math:`\rho_{ab}(r) = T \sum_n G_{ab}(r, i\omega_n) e^{i\omega_n 0^+}`
（:math:`\Sigma`\ の静的部分については厳密、それ以外は\ :math:`O(N_{\rm mat}^{-3})`\ の
裾で評価）から作られます。\ :math:`\Sigma_{\rm fluct}`\ は2次以上のゆらぎ自己エネルギー
です。このオプションなしでは、1つの化学ポテンシャルで吸収できない1次の項（軌道依存の
オンサイト Hartree シフト、オフサイト相互作用の\ :math:`k`\ 依存 Fock 項）は暗黙に
落とされます。オプションありでは理論は全ての結合について1次で厳密になり、
:math:`\Sigma_{\rm HF}`\ は各係数について線形で、ゆらぎを切った計算は常磁性 UHFk の
固定点を再現します。ユーザー指定の平均場（``trans_mod`` / ``green_init``\ ）はバンドに
折り込まれません。バンドは裸の移動積分のままで、平均場は静的自己エネルギーの初期値
:math:`\Delta H = H_{\rm mod} - H_0`\ となるため、二重に数えられることはありません。
（裸のバンドが既に含んでいる相互作用は別の問題です。これには、\ :math:`\Sigma_{\rm HF}`\ から
Hartree-Fock の基準を差し引く補正\ ``flex_hf_double_counting``\ を使えます。
:ref:`flex_hf_double_counting_tutorial`\ を参照してください。）
自己無撞着性は、全自己エネルギー・グリーン関数・分割成分の3つの残差が3反復連続で
``EPS``\ を下回ったときに受理されます（反復ログには\ ``[pass k/3]``\ カウンタとともに
出力されます）。化学ポテンシャルは毎反復ドレスドグリーン関数から解き直されます。

さらに\ ``longitudinal_bond_channels = true``\ とすると、ゆらぎ自己エネルギーは前節の
ボンド拡張した対基底の上で全てのボソン振動数について構築されます。バブル
:math:`\bar\chi_{mm'}(q, i\nu)`\ はドレスドグリーン関数からブロックごとに組み立てられ、
スピン・電荷チャネルは同じ頂点\ :math:`S`\ ・\ :math:`C`\ （チャネル0ブロック：Hartree 部分
:math:`V(q)`\ を含む一般経路の頂点、ボンド対角ブロック：交換交差
:math:`w_t V^{(t)}_{l_1 l_2}(R_m)`\ ）で振動数のバッチごとにドレスされ、有効相互作用は

.. math::

   W = \tfrac{3}{2} S (\chi_s - \bar\chi) S + \tfrac{1}{2} C (\chi_c - \bar\chi) C + W^{(2)}

すなわち3次以上の ring 級数と厳密な2次項\ :math:`W^{(2)}`\ の和です。\ :math:`W^{(2)}`\ は、
チャネル0ブロックでは標準の一般経路の2次カーネルそのもので、同じ加算器で構築されます
（:ref:`flex_second_order_kernel`\ を参照）。
これによりオフサイト係数が全てゼロなら計算は標準の Hartree-Fock FLEX と同一になります。
チャネル0とボンドの混合ブロックでは
:math:`\tfrac{1}{4}(S \bar\chi S + C \bar\chi C)`\ （オフサイト相互作用の交換スケルトンを
1回）、ボンド–ボンドブロックではゼロ（その ring の2次は直接スケルトンの重複）です。
自己エネルギーは

.. math::

   \Sigma_{ab}(k, i\omega_n) = \frac{T}{N} \sum_{q, \nu} \sum_{m m'} \sum_{cd}
   e^{+i(k-q)\cdot(R_{m'} - R_m)}\, W_{(m, c, a), (m', d, b)}(q, i\nu)\,
   G_{cd}(k - q, i\omega_n - i\nu)

で、ボンドの形状因子は\ :math:`W`\ の両端で内線側に付き（:math:`W`\ のブロック
:math:`(m, m')`\ はバブルのブロック\ :math:`(m', m)`\ の位相と対になります）、実空間では
:math:`G`\ の roll として実装されています。結合の2次では、オフサイト相互作用の直接・交換
スケルトンを\ :math:`UV`\ 交差項も含めて厳密に再現します（独立な実空間列挙で固定）。
標準の一般経路も直接スケルトンと
:math:`UV`\ 交差項を厳密に含み、欠けるのは2つのオフサイト頂点の交換スケルトンだけです
（廃止された Takimoto-Hotta-Ueda の式は、2次で直接\ :math:`V^2`\ 項の半分のみを持ち、
:math:`UV`\ 交差項を持ちませんでした）。（``longitudinal_bond_channels = true``\ では、
ボンド分解ブロックは軌道間のものも含め全てのボンドで2次まで厳密です。オンサイトと
ボンドの混合ブロックは、ボンド側を転置した軌道対で読みます。issue #192）。

オフサイトの\ ``Exchange``\ （\ :math:`-J S^+_i S^-_j`\ ）や\ ``PairHop``\
（\ :math:`J P^\dagger_i P_j`\ ）はボンド分解チャネルで受け付けられます
（\ ``flex_hartree_fock``\ のみでは、その1次だけが高次なしに入ることになるため
拒否されます）。どちらも以下と同じ方法で扱われます。Exchange の縦成分はボンド（Fock）交差
（PairHop では縦ボンドチャネルの、逆向きボンドで軌道を入れ替えた結合）であり、2次は
ボンドをまたいでスピン反転頂点と密度頂点が混ざるため、上の規則では表せません。
そこでオフサイトの\ ``Exchange``\ や\ ``PairHop``\ が宣言されている場合は、全ブロックの2次を
ボンド拡張基底で直接、\ :math:`W^{(2)} = \tfrac{1}{2}\sum A(q)\,\bar\chi(q, i\nu)\,B(q)`\
（スピンの添字についての和）として、反対称化した相互作用の全ての要素の組から
全ての配置について組み立てます。2次の自己エネルギーは、試した全ての組み合わせ
（Exchange 単独、オンサイトの Kanamori 項との組、同じボンドや別のボンドの密度項
との組、Heisenberg 型のボンド）で独立な実空間の数え上げと一致します。2次より
高い次数では、FLEX は横方向のスピンゆらぎを縦方向の2つのコピーとして数えるため、
これが厳密なのはスピン回転（SU(2)）対称な相互作用の場合だけです。ボンドについて
これは\ :math:`J_{\rm Exchange} = J_{\rm Hund} - 2 J_{\rm Ising}`\ （各行とその相方）を
意味し、これを満たさないボンドがあると警告が出力されます。厳密な2次には専用の
係数（寄与するスピンの組ごとに\ ``(nvol, ND, ND)``\ の配列2つ。
``longitudinal_bond_memory_cap_gb``\ の見積もりに含まれます）と、各
:math:`(q, i\nu)`\ で組ごとに2回の\ ``ND x ND``\ 行列積が加わるため、オフサイトの
``Exchange``\ を宣言すると写像のコストは目に見えて増えます。非零のオフサイト
``PairLift``\ 行もこの2次に入り、その変位は\ ``longitudinal_bond_max_shells``\ で
残しておく必要があります。

このような計算の通常の
``chi0q``\ ・\ ``chiq_s``\ ・\ ``chiq_c``\ 出力は、最後の写像のボンド分解した量の
:math:`(m = 0, m' = 0)`\ ブロックです。前節の16個の\ ``longitudinal_bond_*``\ 静的キーも
書き出され、要求に応じて動的チャネル全体も出力されます
（``longitudinal_bond_output_full``\ ）。再開: ``sigma.npz``\ は2つの成分を保存し
（``sigma_convention = "split"``\ ）、\ ``flex_hartree_fock = true``\ の計算の初期値には
このアーカイブのみが使えます。旧形式のアーカイブは\ ``hwave_sigma_split``\ で変換します
（``--zero-static``\ 、\ ``--static static.npz``\ 、または UHFk 平均場からは
``--uhfk-trans-mod trans_mod.npz --bare-transfer transfer.dat``\ ）。このバージョンの
適用範囲: スピンフリーの一般スキーム、一様松原格子（CPU または GPU）、副格子なし、外場なし、実数の
オフサイト係数、オフサイトの\ ``Exchange``\ と\ ``PairHop``\ は
``longitudinal_bond_channels = true``\ の場合のみ。解法全体の推定ピーク
メモリは\ ``longitudinal_bond_memory_cap_gb``\ と照合され、振動数バッチはそれに収まる
ように選ばれます。ボンドチャネルを使わない\ ``flex_hartree_fock = true``\ は sparse-ir
基底（\ ``matsubara_basis = "ir"``\ ）でも実行できます。この基底では CPU のみで、一様グリッドでは
どちらの経路も GPU でも実行できます。\ :ref:`IR 基底上の Hartree-Fock <flex_hf_ir_tutorial>`\ を参照してください。

.. _flex_spin_orbital:

スピン軌道 FLEX（実験的機能）
--------------------------------

``enable_spin_orbital = true``\ 、\ ``mode = "FLEX"``\ 、\ ``calc_scheme =
"general"``\ 、\ ``flex_hartree_fock = true``\ のとき、FLEX は全スピン軌道空間で
動作します。グリーン関数・自己エネルギー・感受率は次元
:math:`n_d = 2 n_{\rm orb}`\ の一般化インデックス\ :math:`p = s\, n_{\rm orb} + a`\
（スピンブロック順。\ ``index_convention = "spin_block"``\ で表示）を持ち、
一体ハミルトニアンはたまたまスピン対角であってもこの\ :math:`n_d \times n_d`\ の
形のまま保持されます。自己エネルギーはここでも
:math:`\Sigma = \Sigma_{\rm HF}[G] + \Sigma_{\rm fluct}[G]`\ です
（:ref:`flex_bond_hf`\ を参照）。\ :math:`\Sigma_{\rm HF}`\ は全ての相互作用の
Hartree-Fock 項（Fock 項を含む）で、スピン非対角ブロックを含む全スピン軌道の
同時刻密度で評価されます。UHFk のスピン軌道モードと同じカーネルで構築されます。

ゆらぎ部分は1つの粒子-正孔チャネルです。\ :math:`\Gamma`\ を反対称化した
スピンフル頂点（直接相互作用にそのオンサイト交換交差を加えたもの。スピンフル
RPA が総和する頂点。\ ``spinful_vertex_exchange``\ ）、\ :math:`\bar\chi`\ を
スピン軌道の対基底上の裸のバブルとすると、

.. math::

   \chi = \left[\hat{I} + \bar\chi\,\Gamma\right]^{-1} \bar\chi, \qquad
   V = P\left[\Gamma\left(\chi - \tfrac{1}{2}\bar\chi\right)\Gamma\right]
     = P\left[\Gamma\left(\chi - \bar\chi\right)\Gamma
       + \tfrac{1}{2}\,\Gamma\bar\chi\Gamma\right]

です。第1項は3次以上の ring 級数です。第2項は厳密な2次です。反対称化した頂点は
2次の直接ダイアグラムと交換ダイアグラムを同じように生成するため、係数
:math:`\tfrac{1}{2}`\ が付きます。別個の2次カーネルは必要ありません。
:math:`P`\ は両方の対の2つの軌道を入れ替えます
（:math:`(\mu m) \leftrightarrow (m \mu)`\ ）。これは
:ref:`flex_second_order_kernel`\ の向きであり、この向きでは\ :math:`n`\ 次の項が
:math:`\mathrm{Tr}\,(\bar\chi \Gamma)^n`\ の汎関数微分になるため、近似は保存近似
です。この1つのチャネルが、電荷・縦スピン・横スピンと、スピン軌道相互作用による
それらの混成という全てのスピン構造を同時に担います。スピン・電荷の分離はないため、
:math:`\chi`\ は\ ``chiq.npz``\ に\ ``chiq``\ として、
``chi_convention = "spin_orbital"``\ とともに書き出されます。

実装は次の2つの方法で検証されています。

- *厳密対角化との2次の比較。* 3軌道の1サイト模型にランダムなスピン混成一体項を
  加えた系で、ゆらぎ自己エネルギーの\ :math:`O(x^2)`\ 係数が厳密な残差
  :math:`\Sigma_{\rm ED} - \Sigma_{\rm HF}[\rho_{\rm ED}]`\ の係数と、全ての
  相互作用型（``CoulombIntra``\ 、\ ``CoulombInter``\ 、\ ``Hund``\ 、\ ``Ising``\ 、
  ``Exchange``\ 、\ ``PairHop``\ 、\ ``PairLift``\ ）について相対
  :math:`2 \times 10^{-3}`\ 以内で一致します（スピン非対角ブロックを含む）。
- *スピン保存極限。* スピン対角な模型をスピン軌道の表記で書き、スピン回転不変な
  オンサイト相互作用（``CoulombIntra``\ 、\ ``CoulombInter``\ 、\ ``Hund``\ 、
  ``Exchange``\ 、\ ``Ising``\ 、\ ``PairHop``\ 。
  :math:`J_{\rm Exchange} = J_{\rm Hund} - 2 J_{\rm Ising}`\ ）を与えると、その
  自己無撞着解はスピンフリーの Hartree-Fock FLEX の解と丸め誤差の範囲で一致します
  （自己エネルギーの両成分、\ :math:`\mu`\ 、\ :math:`N`\ ）。

スピン回転不変性がない場合、2つの FLEX の形は2次では一致しますが、それより高次で
異なります。スピンフリーの形\ :math:`\tfrac{3}{2}\hat{U}^s \chi_s \hat{U}^s`\ は
2つの横スピンゆらぎを縦スピンゆらぎの複製として数えます。これが厳密なのは
SU(2) 対称な相互作用の場合だけです。一方\ :math:`\Gamma`\ は横チャネルを実際の
頂点で総和します。そのため\ ``Hund``\ 、\ ``Ising``\ 、\ ``Exchange``\ を単独で
宣言した場合や、\ :math:`J_{\rm Exchange} \neq J_{\rm Hund} - 2 J_{\rm Ising}`\ と
なる組では、3次以降で結果が異なります。\ ``PairLift``\
（:math:`\Delta S_z = 2`\ ）はそもそもスピンを保存しません。スピンフリーの一般経路は
その厳密な2次を保持しますが、それより高次の横成分を担うチャネルを持ちません。
スピン軌道 FLEX はこれを含みます。

この版の適用範囲:

- ``flex_hartree_fock = true``\ の一般スキーム（このスイッチのその他の条件も適用）
- ``longitudinal_bond_channels``\ なしでは、オンサイトおよびセル内
  （\ :math:`\mathbf{R} = 0`\ ）の相互作用のみ（オフサイト相互作用の交換交差は
  :math:`\mathbf{q}`\ のみの頂点では表せないため。オフサイトの行は拒否されます）。
  ``longitudinal_bond_channels = true``\ ではオフサイトの行を受け付けます（下の
  「ボンドチャネル」を参照）
- \ ``CoulombInter``\ ・\ ``Hund``\ ・\ ``Ising``\ ・\ ``Exchange``\ ・\ ``PairLift``\ の
  係数の虚部は拒否されます
- ``spinful_vertex_exchange = true``
- ``sigma_init``\ ・\ ``trans_mod``\ ・\ ``green_init``\ はなし（計算は裸の
  Hartree-Fock 状態から始まります）
- Extern 場を受け付けます。ファイルは物理軌道の添字で書き、バンドに
  ``coeff_extern``\ :math:`\cdot H_1 \otimes \sigma^z`\ （上向きスピンが
  :math:`+`\ 、下向きスピンが\ :math:`-`\ ）を加えます。\ :math:`H_1`\ がオンサイトなら
  Zeeman 場です（\ :ref:`sc_spin_polarized`\ を参照）。

reduced スキームはスピン軌道入力を拒否します。Eliashberg ソルバー
（\ ``hwave_sc``\ ）は、ボンドチャネルを使わない計算のスピン軌道 FLEX の出力を
``frequency = "static"``\ （\ :ref:`sc_spin_orbital`\ を参照）でも
``frequency = "dynamic"``\ （\ :ref:`sc_spin_orbital_dynamic`\ を参照）でも読みます。ボンドチャネルを
使う計算については後述します。\ ``hwave_tsweep``\ は
``warm_start = false``\ で実行できます（スピン軌道 FLEX は初期値を受け付けないため）。

**ボンドチャネル。** ``longitudinal_bond_channels = true``\ では、1つのスピンフルな
チャネルをスピン軌道 Eliashberg のボンド経路（\ :ref:`sc_so_bond_static`\ ）と同じ
（スピン軌道の対）\ :math:`\times`\ （ボンド）基底の上で総和します。\ :math:`B`\ 個の
ボンドチャネル\ :math:`m`\ （オンサイト点と、宣言されたすべてのオフサイトの変位。反転に
ついて閉じています）で、スロットは\ ``ND = B n_d^2``\ 個です。ボンド頂点\ :math:`\Gamma_B`\ は、
各行をそれ自身のボンドに置いた反対称化スピンフル頂点です。オフサイトの行の直接部分は
:math:`\mathbf{q}`\ の関数としてオンサイトのチャネルに、交換交差はその変位のチャネルに
入ります。ドレスした Green 関数から作ったボンド分解バブル\ :math:`\bar\chi_B(q, i\nu)`\ を
すべてのボソン振動数で用いて、

.. math::

   \chi_B = \left[\hat{I} + \bar\chi_B\,\Gamma_B\right]^{-1} \bar\chi_B, \qquad
   W = P_B\left[\Gamma_B\left(\chi_B - \tfrac{1}{2}\bar\chi_B\right)\Gamma_B\right]

となり、自己エネルギーはスピン軌道インデックス上での\ :ref:`flex_bond_hf`\ のボンド輸送
（\ :math:`W`\ の両端で内線にボンドの形状因子が付く）です。\ :math:`P_B`\ はオンサイトの
経路の軌道の入れ替え\ :math:`P`\ を各ボンドチャネル内で行うもので、
:math:`P_B[M]_{(m;\,x y),(m';\,z w)} = M_{(m;\,y x),(m';\,w z)}`\ です（チャネルの反転も
位相もありません）。厳密な部分は、すべての行（オフサイトの行と複素数の\ ``PairHop``\ を
含む）の\ :math:`\Sigma_{\rm HF}[G]`\ 、すべての行の直接・交換の2次
（\ :math:`\tfrac{1}{2}\Gamma_B\bar\chi_B\Gamma_B`\ の項）、それより高次ではボンド分解した
スピンフルチャネルの ring 級数です。\ :math:`B = 1`\ ではオンサイトのスピン軌道 FLEX に
なり、SU(2) 極限では\ :ref:`flex_bond_hf`\ の非スピン軌道のボンド FLEX を再現します
（自己エネルギーはスピンの単位行列との積になり、感受率はその電荷・縦スピン・横スピンの
チャネルに射影されます）。計算、キー、メモリ、出力は\ :ref:`flex_so_bond_tutorial`\ に
まとめています。この版では CPU で、\ ``gpu = true``\ では GPU で動作し
（\ :ref:`flex_so_bond_gpu`\ ）、\ ``chi0q``\ /\ ``chiq``\ を最後の SCF 反復の
チャネル 0 ブロックとして書き出します。\ ``longitudinal_bond_output_full = true``\ では、
最終 Green 関数のスピン軌道ボンドアーカイブも書き出します（\ :ref:`flex_so_bond_archive`\ ）。
``hwave_sc``\ はその\ ``green.npz``\ をボンド経路で\ ``[eliashberg] bond_green``\ により
読み（\ :ref:`sc_so_bond_green`\ ）、そのボンドアーカイブを動的なボンド経路で
``chi0q_mode = "flex"``\ により読みます（\ :ref:`sc_so_bond_dynamic`\ ）。FLEX のみの\ ``hwave_tsweep``\ は、上と同じく\ ``warm_start = false``\ で
これを実行します。

.. [1] `K. Yoshimi, T. Kato, H. Maebashi, J. Phys. Soc. Jpn. 78, 104002 (2009). <https://journals.jps.jp/doi/10.1143/JPSJ.78.104002>`_
