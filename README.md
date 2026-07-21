# CalculiX HINGE2 + UB — Linear Baseline

用 CalculiX 的 `*USER ELEMENT` 機制實作出兩個原生不支援的元件：

- **HINGE2**（`UH`）— 2節點轉動鉸（線性彈簧）
- **UB** — 2D 彈性樑元素（含座標轉換），繞開原生 B31 樑元素跟 HINGE2 架構不相容的問題（B31 在前處理階段被展開成實體+MPC，HINGE2 走 `*USER ELEMENT` 直接組裝，兩套機制不相容）

驗證涵蓋：懸臂彎曲、軸向受力、任意角度樑軸（座標轉換）、垂直柱門型框架幾何、HINGE2+UB組合的內力自平衡。

下一步：非線性 M-θ（塑性鉸）。
