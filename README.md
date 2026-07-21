# CalculiX 集中塑性鉸開發：HINGE2 + UB

在開源有限元程式 [CalculiX](http://www.calculix.de/) 裡，用 `*USER ELEMENT` 機制實作出原生不支援的兩種元件：

- **HINGE2**（`UH`）— 2節點轉動鉸，支援彈塑性 M-θ 關係（單調載重）
- **UB** — 2D 彈性樑（含座標轉換），繞開 CalculiX 原生 B31 樑元素跟 HINGE2 架構不相容的問題

最終在 CalculiX 上重建了一個門型鋼構 pushover 分析，跟 OpenSeesPy 的集中塑性鉸模型交叉驗證，`K`/`Hu` 誤差在 `0.00002%` 等級。完整過程、包含中間踩過的坑，見 `docs/`。

## 給任何人（含另一個 AI session）的起手式

**這是原始碼修改 + 測試檔，不是可以直接執行的東西**——需要先重建 CalculiX 編譯環境：

```bash
# 1. 開 deb-src（Ubuntu 預設關閉）
sed -i 's/^Types: deb$/Types: deb deb-src/' /etc/apt/sources.list.d/ubuntu.sources
apt-get update

# 2. 裝編譯依賴
apt-get install -y gfortran libspooles-dev libarpack2-dev liblapack-dev libblas-dev

# 3. 抓 CalculiX 2.21 官方原始碼（不要相信任何舊 tarball，版本一定要現抓）
mkdir -p work && cd work
apt-get source calculix-ccx
ln -s "$(pwd)/calculix-ccx-2.21/ccx_2.21" CalculiX
cd ..

# 4. 把這個 repo 的 src/ 底下所有檔案複製過去覆蓋
cp src/*.f src/*.c src/Makefile.inc src/Makefile.sandbox work/CalculiX/src/

# 5. 編譯
cd work/CalculiX/src
make -f Makefile.sandbox -j4

# 6. 跑測試（tests/ 底下每個 .inp 都是獨立驗證案例）
./ccx_2.21 -i ../../../tests/portal_frame_calculix_dispctrl
```

## 目錄結構

```
src/     -- CalculiX 原始碼修改（可直接覆蓋官方 2.21 對應檔案）
tests/   -- 所有驗證用 .inp 案例，由簡到繁
docs/    -- 完整開發過程文件、設計決策、已知限制
results/ -- 側推曲線數據與跟 OpenSeesPy 的比對圖
```

## 先讀哪份文件

1. `PROJECT_STATUS.md` — 10秒版現況儀表板
2. `docs/calculix_pushover_report_v1.md` — 非線性/NLGEOM/最終四方比較的完整報告
3. `docs/CalculiX_HINGE2_UB_handoff_v2.md` — 線性階段（HINGE2/UB本身、座標轉換）的完整交接文件

## 已知限制（誠實列出，不要略過）

- HINGE2 的彈塑性 M-θ **只對單調（不反轉）載重正確**，反覆載重下會算錯（沒有保存降伏歷史狀態）
- UB 的 `E` 直接從 `prop` 陣列讀，不是走 CalculiX 標準材料系統（`*ELASTIC` 卡在 `.inp` 語法上必須存在，但數值不會被讀取）
- `NLGEOM` 同時會打開幾何非線性，這跟 OpenSeesPy 參考模型的線性幾何假設不完全對等（影響量級未單獨量化）
- 平移方向用「很大但有限」的剛性彈簧模擬剛接，不是真正運動學約束

## 授權

CalculiX 本身是 GPL，這裡的修改沿用相同授權。
