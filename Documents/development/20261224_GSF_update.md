# mdspass3 GSF 機能改修 v2（2026-12-24）

**v2:** 手動RelaxもGSF Scanと同じ全原子z方向緩和に統一。旧版からの追加変更は rigid_shift.cpp、CreateConfigWindow.cpp、main.cpp の3ファイル。myheader.h は旧版と同一。初回適用用として4ファイルを同梱。

## 適用
2026-12-23 に提供された src.zip（GitHub main 7d4045a の src と改行以外一致）を基準にした置換用4ファイルです。既存の src をバックアップし、同梱 src/ 内の4ファイルだけを上書きして再ビルドしてください。CMakeLists.txt、通常のMDルーチン、力計算ルーチンには変更を加えていません。GitHubや配布exeはまだ更新していません。

## 操作（GUI）
1. examples/CONFIG.GSF_Al_111 または CONFIG.GSF_Cu_111 を作業ディレクトリに置いて読み込む。通常の CONFIG 読み込みで使用できる形式。EAM Mishin、全3方向周期境界を有効にする。MDは停止する。
2. Create Config > Rigid shift (xy plane) を開く。x=[11-2], y=[-110], z=[111] のFCCモデルです（72原子）。既存モデルを自作する場合もセル1,2をxy平面に置き、すべり面は原子層間に設定する。
3. 以下を入力する。dx は1周期を24分割した値。両軸の移動量はÅ。
   - Cut z (frac.): 0.5（セル第3方向の分率座標）
   - dx (A): Al 0.20667570 / Cu 0.18447720
   - dy (A): 0
   - dz (A): 0（GSF専用。手動Shiftでは非ゼロも可）
   - Nx intervals: 24、Ny intervals: 0
   - Relax normal (all): ON、Max iterations: 500、Ftol (eV/A): 0.01
   - GSF Scan を押す。25点を計算し、元の構造に戻る。
4. Relax normal (all) をOFFにすることで未緩和曲線も評価できる。出力は作業ディレクトリに毎回上書きされるため、比較時は名前を変更して保存する。
5. 手動で単一の変位を評価する場合は Shift → Relax all (z) を実行する。Relax all (z) は上下両半分の全原子についてx,yおよびセルを固定したままzのみ緩和する。Cut z はShift時にのみ使用し、手動Relax時は不要。Relax normal (all) のチェックは自動GSF Scanにのみ作用する。手動Relaxは現在の構造を緩和したまま保持する（Scanは元の構造に復元）。
6. 2D は Nx, Ny と dx, dy を設定する。点数は (Nx+1)*(Ny+1)。一方を0で1D。最大10001点。計算中は同期処理でGUIが一時的に応答しなくなる場合がある。大規模モデルや密な走査は時間がかかる。

## 出力
gsf.csv: ux_A,uy_A,energy_eV,gamma_mJ_m2,max_force_eV_A,iterations,converged,area_A2,mode,status
- energy_eV: セル全体のポテンシャルエネルギー
- gamma = (E(u)-E(0))/A。セル第3ベクトルに同じ面内変位を足すことで完全周期境界下にすべり面を1つだけ作る（面積で1回割る）。
- 全原子を面法線(z)方向に緩和。面内座標・セル固定。各点は同一の初期構造から開始、原点にも同じ緩和処理を適用。MDや速度、固定フラグには手を加えない。
- converged=1 は収束、0 は非収束、NA は緩和なし。status=not_converged の値は暫定値。原点の非収束や無効なエネルギーでは走査を中断。途中までのCSVは完全な結果として使わない。
- gsf.d: 旧形式を維持（3列、変位Å、eV/atom）。原点を含め、変位は相対値に変更した。収束フラグはないため新規演習にはCSVを推奨。

## 変更
- rigid_shift.cpp: GSF走査、正規化、独立した拘束エネルギー最小化（バックトラッキング付き最急降下）、厳密な周期像列挙、入力検査、出力と状態復元。手動Shiftのdzでグループ判定を旧セル基準に修正。手動Relaxも自動GSF Scanと同じ全原子z方向緩和に統一し、従来の下半分完全固定を廃止。MDを使わない拘束エネルギー最小化。
- CreateConfigWindow.cpp: GSF用GUI項目追加、単位表示、手動ボタンを Relax all (z) に改称。
- main.cpp / myheader.h: 変数宣言、既定値（Nx=10, Ny=0、500反復、0.01 eV/Å、緩和ON）。
- GSFは現時点でMorse、GEAM、Mishin EAM（単元素Al/Cu/Ni/Au、book.algo=1）に限定。任意のポテンシャルに対する動作は未検証。普通のMDでは元の近接原子探索を引き続き使用。GSF後は元の構造でエネルギーと近接表を再計算する。
- 既存原子固定フラグは保持するが、GSF Scanの緩和時・手動Relax時とも緩和条件は全原子z方向となる（既存固定フラグとは独立）。

## 検証
LinuxのGCC C++20で、新しいrigid_shift.cpp、元のAtom/Cellクラス、周期距離、近接表割り当て、実際のMishin EAM/GEAM/Morse力計算コードをリンクしたヘッドレス試験。GUIダイアログ、描画用bond_set、potential()ディスパッチはテスト用の置換実装。GitHub配布potのAl/Cuポテンシャル表を使用した。全GUIアプリのビルド・実行ではない（環境にFLTK等開発ライブラリなし）。Windows/macOS/Linux GUIでの動作確認は未実施。

Al/Cu共通: x方向25点の剛体・緩和走査、2x3区間の二次元走査(12点)、周期端点の一致、各点エネルギー/面積換算、緩和後エネルギーが剛体より低い、全点の残留法線力が0.01 eV/Å以下、元の座標・セル・速度・固定フラグの復元、非収束フラグ（maxstep=1）、非周期境界の拒否、dz Shiftのグループ判定をassertで確認。GEAM/Morseは剛体走査の周期端点を確認（緩和は未検証）。
- Al: ISF 約149.99 mJ/m²、原点からISFまでの離散点最大値（USF近似）174.37 mJ/m²、最大17反復。
- Cu: ISF 約44.60 mJ/m²、USF近似163.03 mJ/m²、最大15反復。

追加検証（v2）：同一変位（走査方向の格子並進周期の1/4）で自動GSFと手動 Shift → Relax all (z) を比較。
| 材料 | 全エネルギー差 (eV) | 緩和後の最大法線力 (eV/Å) | 下半分最大z移動 (Å) | 上半分最大z移動 (Å) |
|---|---:|---:|---:|---:|
| Al | 5.68e-14 | 0.008063 | 0.040068 | 0.040068 |
| Cu | 3.98e-13 | 0.009246 | 0.012824 | 0.012824 |

上下両半分の原子が実際にz方向に動くこと、x,y座標・セル・速度・固定フラグが変化しないことをassertで検証。既存の全回帰試験もPASS。

上述のISF/USF値は72原子・9層、固定セル、24区間、指定ポテンシャルの試算値。厚さ、格子定数、変位分割、力許容値の収束検討は別途必要。USFは全周期の最高値ではない。

tests/results/ にCSV、ログ、tests/ に再現用ソースと実行スクリプトを収録。実機での初回確認は上のサンプルでGSF Scanを実行し、gsf.csvを比較する。WindowsのビルドとGUI動作が確認できてからGitHubを更新するのが望ましい。
