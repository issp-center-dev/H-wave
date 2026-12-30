.. _Ch:StdFace:

StdFaceを用いた相互作用ファイルの作成
========================================

StdFaceライブラリのコンパイル
------------------------------

H-waveで使用する相互作用定義ファイルは、StdFaceライブラリを使用することで簡単に作成することができます。
以下ではStdFaceライブラリを使用した入力ファイルの作成を行う方法を記載します。

H-waveに対応した StdFace ライブラリは以下から取得できます。

.. code-block:: bash

    $ git clone https://github.com/issp-center-dev/StdFace.git

ダウンロード終了後、以下のコマンドでコンパイルを行います。

.. code-block:: bash

    $ cd StdFace
    $ mkdir build && cd build
    $ cmake -DHWAVE=ON ..
    $ make

コンパイルに成功すると、\ ``src``\ ディレクトリに実行ファイル\ ``hwave_dry.out``\ ができます。

StdFaceライブラリの使用
------------------------------

``hwave_dry.out``\ の入力ファイルはサンプルディレクトリ内の\ ``stan.in``\ ファイルにそれぞれ置いてあります。
ファイルの内容は以下のとおりです。

.. literalinclude:: ../rpa/sample/stan.in

- ``model``\ は対象となる模型を指定するキーワードです。現状では電子数を固定したHubbard模型\ ``Hubbard``\ のみに対応しています。
- ``lattice``\ は結晶構造を指定するキーワードです。 ここでは正方格子\ ``square``\ を選択しています。\ ``W``, ``L``\ は格子のサイズです。
- ``t``\ は最近接サイト間、\ ``t0'``\ は対角方向 (1,1) の次近接サイト間のホッピングのパラメータです。\ ``t1'``\ はもう一方の対角方向 (1,-1) のもので、\ ``t'``\ は両方をまとめて指定します。\ ``transfer.dat``\ には、これらに負号を付けた値が出力されます。
- ``U``\ 、\ ``V``\ はそれぞれオンサイト、最近接サイト間のクーロン相互作用のパラメータです。
- ``calcmode``\ は出力形式を指定します。
  ``"uhfk"``\ または\ ``"rpa"``\ を指定した場合はWannier90(-like)形式の入力ファイルを生成します。
  ``"uhfr"``\ を指定した場合はH-waveの実空間UHFプログラムUHFr向けの入力ファイルを出力します。
  デフォルトは\ ``calcmode = "uhfk"``\ です。
- ``exportall = 0``\ はWannier90(-like)形式の出力から値がゼロの成分を省き、コンパクトにするオプションです。
  
入力ファイルの詳細については、:ref:`Ch:HowToExpert` , :ref:`Ch:HowToWannier90` , :ref:`Ch:HowToWannier90_rpa`\ のセクションを参照してください。

上記のファイルを入力ファイルとして、\ ``hwave_dry.out``\ を以下のコマンドで実行します。
実行ディレクトリに同名のファイルがあると上書きされますので、新しいディレクトリで作業します。

.. code-block:: bash

    $ mkdir stdface_work && cd stdface_work
    $ cp path_to_Hwave/docs/tutorial/Hubbard/RPA/stan.in .
    $ path_to_StdFace/build/src/hwave_dry.out stan.in

実行終了後、実行ディレクトリに幾何情報ファイル\ ``geom.dat``\ 、相互作用定義ファイル\ ``transfer.dat``, ``coulombintra.dat``, ``coulombinter.dat``\ が生成されます。
これらは、RPA のチュートリアルで使用するファイルと同じ内容です。
StdFaceライブラリで指定できる格子や相互作用の種類については、 HΦもしくはmVMCのマニュアルにあるスタンダードモードの入力ファイル形式を参照してください。

