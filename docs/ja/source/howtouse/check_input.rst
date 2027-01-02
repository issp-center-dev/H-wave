.. _check_input:

***********************************
計算の前に入力を確認する
***********************************

``hwave_check`` は、入力ファイルとそこに書かれたファイルを読み、各プログラムが拒否する点や
警告する点を報告します。計算は行わず、ファイルも書き出しません。

.. code-block:: bash

   $ hwave_check input.toml

計算を始めるのと同じディレクトリで実行してください。プログラムは、入力に書かれたファイル名を
カレントディレクトリからの相対パスとして扱います。 ``hwave_tsweep`` の ``path_to_input`` だけは、
入力ファイルのあるディレクトリが基準です。ファイルの代わりに、 ``.toml`` ファイルがちょうど一つ
あるディレクトリも指定できます。

たとえば、RPA のチュートリアル（ ``docs/tutorial/Hubbard/RPA`` ）の入力で、キーの綴りを誤り、
数値を引用符で囲み、ファイルを一つ欠いた場合の出力は次のとおりです::

   input.toml: checked for hwave
     error: line 12: [mode.param] unknown key 'Nmatt'. Did you mean 'Nmat'?
     error: line 8: [mode.param] T must be a number, got '0.5'. Remove the quotes.
     error: [file.input.interaction] CoulombInter: ./coulombinter.dat: no such file.
   Checked:
     - the TOML syntax
     - the names of the sections and keys, and the values
     - the input files exist and can be read
   Not checked:
     - the settings against the contents of the files: the files have errors
   3 error(s), 0 warning(s)

問題のない入力では、最後に ``no problems found by these checks`` と表示されます。これは、
一覧に示した検査についてだけの結果です。 ``Not checked`` に挙げた点で計算が止まることはあり、
計算が収束するか、結果に意味があるかは、どの検査からも分かりません。

.. _check_input_programs:

対象のプログラム
================

一つの入力ファイルを複数のプログラムで使うことがあります。 ``hwave_check`` は、対象を
セクションから選びます。

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - 入力にあるセクション
     - 対象
   * - ``[continuation]``
     - ``hwave_tsweep``
   * - ``[eliashberg]``\ （ ``[continuation]`` はない）
     - ``hwave`` と ``hwave_sc``
   * - どちらもない
     - ``hwave``

オプション ``--program`` を付けると、指定した一つのプログラムだけを対象にします。
``--program hwave_sc`` では、先に行う RPA または FLEX の計算の結果がないと警告になります。
オプションがなければ、そのファイルはこれから ``hwave`` が書き出すので、お知らせにとどめます。

検査の内容
==========

- TOML の文法。
- セクションとキーの名前、およびすべての値。各プログラムが開始時に行う検査と同じです
  （\ :ref:`troubleshooting_toml`\ ）。
- 入力ファイル。存在すること、読めること、数値が有限であること。
- 設定とファイルの内容の組み合わせ。

  - ファイルの中のサイト、スピン、軌道の番号が、模型の範囲にあること。
  - 一体項のエルミート性。UHFr と UHFk では、違反の扱いは ``strict_hermite`` に従います。
    RPA、FLEX、 ``hwave_sc`` は 7 列の ``Transfer`` を自分では検査しないので、ここでは警告に
    なります。9 列の ``Transfer`` と ``Extern`` では、エラーになります。
  - 電子数が状態数に収まること。
  - ``calc_scheme`` とペアリングの設定が、与えた相互作用に対応していること。
  - 以前の計算のアーカイブに、読み込む配列があること。記録された ``Nmat`` や温度が違うときは
    警告になります。
  - ``[continuation] resume = true`` のとき、この設定で再開できるスイープが出力ディレクトリに
    あること。

UHFr と UHFk は、反復を始める直前まで検査します。RPA、FLEX、 ``hwave_sc`` は早い段階で大きな
配列を確保するため、プログラム自身の検査の一部は計算のときに行われます。その旨は
``Not checked`` に表示されます。

``--no-files`` を付けると、入力の TOML ファイルだけを読みます。

レベルと終了ステータス
======================

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - レベル
     - 意味
   * - ``error``
     - プログラムが入力を拒否するか、途中で失敗します。
   * - ``warning``
     - 計算は行われますが、意図と違う動作になるかもしれません。
   * - ``info``
     - お知らせです。たとえば、前の段階の計算がこれから書き出すファイルについてです。

終了ステータスは、エラーがなければ 0、一つでもあれば 1、読む入力がなければ 2 です。警告では
変わらないので、ジョブスクリプトでは次のように使えます。

.. code-block:: bash

   hwave_check input.toml && hwave input.toml

``--json`` を付けると、同じ報告を、ほかのプログラムで読める JSON で出力します。JSON には
``ok`` もあり、見つかった点はプログラムごとに一つずつ並びます。

Python から使う
===============

.. code-block:: python

   from hwave.check import validate

   report = validate("input.toml")
   if not report.ok:
       for finding in report.findings:
           print(finding.level, finding.line, finding.message)

``validate(path, program=None, *, files=True)`` では、コマンドと同じ選択ができます。
返される報告には、次の属性があります。

- ``findings``: 見つかった点。それぞれに ``level``\ 、 ``code``\ 、 ``message``\ 、
  ``table``\ 、 ``key``\ 、 ``file``\ 、 ``line``\ 、 ``suggestion``\ 、 ``program`` が
  あります。 ``code`` は ``"unknown-key"`` や ``"missing-file"`` のような、問題の種類を表す
  短い名前です。判定には、メッセージの文章ではなくこれを使ってください。
- ``ok``: エラーが一つもなければ真です。
- ``path``: 検査した TOML ファイルです。
- ``programs``\ 、 ``checked``\ 、 ``not_checked``: コマンドの出力に並ぶものと同じです。

入力に問題があっても、例外は送出されません。入力を読めないときは ``OSError``\ 、
``program`` が正しくないときは ``ValueError`` になります。同じプロセスの別のスレッドで計算して
いる間は、 ``validate`` を呼ばないでください。
