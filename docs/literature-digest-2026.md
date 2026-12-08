# RSA 数学前沿调研（截至 2026-12）

> 调研范围：非量子（经典）路线下，RSA 密码分析在**数学**层面进展最快、最前沿的方向。
> 环境：D:\Objet\2026\ai\rsa，空目录，本文为第一份调研笔记。

## 0. 一句话结论

**「最前沿」要分两种问法，答案不同：**

| 问法 | 答案 | 状态 |
|---|---|---|
| 哪条数学路线在**持续产出新的理论界与可落地攻击**？ | **格基密码分析 + Coppersmith 小根方法**（数论 × 格论 × 多变量多项式系统） | 活跃、有富矿、理论未封顶 |
| 哪条路线在**刷新最大被分解整数**？ | **GNFS / 计算代数数论** | 记录刚爆发，但增量几乎全是工程，不是数学 |

2026 年 9–11 月发生的三件事（RSA-260、RSA-896、RSA-270）让全世界以为「RSA 数学被突破了」，
实际上**数学一行没变**：变的是「把 1993 年的 GNFS 搬到 GPU 上，并用 AI agent 做调优」这件事的成本。
真正在数学上还在往前拱的，是 Coppersmith 那一支。

---

## 1. 2026 年发生了什么（时间线）

| 日期 | 事件 | 规模 | 代价 | 性质 |
|---|---|---|---|---|
| 2020-02-28 | RSA-250 | 829 bit / 250 digit | ~2700 CPU 核年 | 上一个世界纪录 |
| 2026-09-03 | **RSA-260**（Cognition, Eric Lu） | 862 bit / 260 digit | ~4,900 GPU-days ≈ 13.5 GPU年 ≈ **$400k** | GPU 化 GNFS |
| 2026-09-19 | RSA-896 | 270 digit / 896 bit | 同上流水线 | 同上 |
| 2026-11-12/18 | **RSA-270**（Adithya Balaji 独立复现） | 895 bit / 270 digit | CADO-NFS + cuda-sieve | 独立第三方复现 |

**关键事实（来自 Lu 本人的拆解）：**

- 总墙钟时间 1,344,878 s ≈ 15.6 天（2026-08-18 → 09-03），但只占其集群个位数百分比；
- 开销拆分：多项式选择 643 GPU-days（作者自称「操作者无能」导致异常偏高）、**格筛 3,813 GPU-days**、线性代数 467 GPU-days；
- 改造内容：CADO-NFS 的 stage-1 polyselect GPU 化（借 msieve）、**全新 GPU 格筛器（替代 las）**、dup/purge/merge/replay 并行化、**GPU block Wiedemann**、GPU sqrt；
- 工程方法：平均 3 个、峰值 18 个并发 Devin 会话，由 AI agent 完成「读代码→设计实验→跑基准→改实现」的闭环；
- 外推：**RSA-1024（309 digit）≈ 78× RSA-260 的算力 ≈ $30M**；对 **RSA-2048 基本无影响**（还差约 10^9 倍，$10^16 量级）。

**结论**：所谓「RSA-1024 已进入可达范围」，是把「国家项目」变成了「一家公司一个季度的预算」。
这是**成本工程**的胜利，不是**数学**的胜利。

---

## 2. 三条赛道对比

| 维度 | A. GNFS / 计算数论 | B. 格 + Coppersmith | C. 复杂度理论 |
|---|---|---|---|
| 攻击对象 | 规整密钥（p,q 随机且正常） | **结构化/弱密钥** | 无（保证上限与下界） |
| 数学工具 | 代数数论、筛法、光滑数分布、稀疏线性代数 | LLL/BKZ、格上的小根、多变量多项式消元 | 解析数论、代数几何（capacity theory）、计算复杂性 |
| 近 3 年增量 | 90% 工程（GPU/AI），10% 常数优化 | **新界、新场景、新构造持续出现** | 无条件化、近最优算法 |
| 攻击现实系统 | 极少（成本太高） | **绝大多数真实 RSA 事故** | 不直接 |
| 上限 | L_N[1/3, 1.923]，α=1/3 没人能降 | 单变量已被证明最优（N^{1/d}），**多变量未封顶** | — |

---

## 3. 赛道 B：格 + Coppersmith —— 数学上真正的前沿

### 3.1 骨架（必须先吃透的 5 篇）

1. **Coppersmith 1996**：模 N 的单变量多项式，若根 |x0| < N^{1/d}，可在多项式时间求出。
2. **Howgrave-Graham 1997**：把「小根」转成「短向量」的引理，让 LLL 直接可用（今天的实现都基于此重述）。
3. **Boneh–Durfee 1999**：把密钥方程 ed − kφ(N) = 1 变成双变量小根问题，得到 **d < N^0.292**；
   作者猜想真实界可能是 **N^0.5** ——**至今未解**，这是该领域最著名的开放问题。
4. **May / Herrmann–May / Jochemsz–May**：多变量、多多项式的构造策略（unravelled linearization 等）。
5. **Coron**：简化 Coppersmith 算法，使工程化变得可行。

### 3.2 2024–2026 的活跃子问题（按热度）

**(a) 小私钥攻击（small-d）——最活跃**

- ePrint 2024/1331《Practical Small Private Exponent Attacks against RSA》：把 d < N^0.292 从「理论」推到「实践可跑」。
- DCC 2023（s10623-023-01295-5）：实测在 1024-bit 模数上打穿 **d ≤ N^0.285**。
- Springer 2025《Improving RSA Cryptanalysis: Combining Continued Fractions and Coppersmith's Techniques》。
- Sci Rep 2025《A note on the analysis of Herrmann–May lattices for small exponent RSA》。
- 2026 Zheng 等《A Hybrid Attack on Small Private Exponent RSA via Continued Fractions and Lattices》。
- 2026 Urroz（ePrint 2026/1295 / arXiv 2606.24717）：给出 p+q 的部分信息时，对 Wiener 连分数攻击的简单改造即可扩展适用范围。

**(b) 部分密钥泄露（PKE, Partial Key Exposure）**

- CIC 2024《Small Public Exponent Brings More: Improved Partial Key Exposure Attacks against RSA》。
- Cybersecurity 2024《New partial key exposure attacks on RSA with additive exponent blinding》——针对**指数盲化**（抗侧信道手段）反而引入的新攻击面。

**(c) 隐式分解 / 共享比特（implicit factorization）**

- 起点：May–Ritzenhofen（只知道「两个模数的素因子共享若干比特」就能分解）。
- J Supercomputing 2024《An optimal bound for factoring unbalanced RSA moduli via Generalized Implicit Factorization》——同时优化 MSB/LSB 情形。
- LNCS 2026《A New Attack on an RSA Variant with Primes Sharing Most Significant Bits》。

**(d) 把筛法思想搬进密钥恢复（2026 新苗头）**

- Hittmeir, arXiv 2611.06427《Private key sieves for improved attacks on RSA》（2026-11-04）——
  用「私钥筛」替代/增强格方法，属于**两类数学工具的杂交**，值得盯。

### 3.3 为什么它「前沿」而不是「已解决」：天花板在哪

- **单变量已封顶**：Chinburg–Hemenway–Heninger–Scherr 2016（capacity theory）证明 Coppersmith 的 N^{1/d} 是**最优**的——
  不存在任何辅助多项式能突破到 N^{1/d+ε}，**除非 N 本身有小因子**。
  → 这意味着「继续堆 LLL 维度」在单变量上注定收益递减。
- **多变量没有对应的最优性定理**：Boneh–Durfee 一类构造的「能推到多远」仍是开放的，
  这就是为什么 2026 年还能不断出现新论文——**这里的上界是靠猜的，不是证出来的**。
- **格本体在变强**：AH-BKZ（ePrint 2026/1876）等把 G6K 系 SVP 求解器的内存瓶颈往下压，
  直接抬升所有格攻击（也同时威胁 PQC 参数）——这是「基础设施级」的进展。

---

## 4. 赛道 A：GNFS 的数学还剩什么

GNFS 四步：多项式选择 → 格筛 → 稀疏线性代数（Wiedemann）→ 平方根。数学上的真实瓶颈：

1. **光滑性启发式（smoothness heuristic）**：整个 L[1/3] 复杂度建立在「筛出的数足够光滑」的**未证明假设**上。
2. **多项式选择质量**：Murphy-E 评分、alpha 与 root optimization，长期是「几个百分点」级别的竞争。
3. **线性代数的稀疏结构**：block Wiedemann 的并行度与内存墙。
4. **筛法区域与参数**：这是 GPU 化收益最大的地方（也是 2026 记录的全部来源）。

理论侧 2026 的动静：

- **《Unconditional Integer Factorization in Time L_N[1/3, O(1)]》（2026-11-25, alphaXiv 预印本）**：
  给出**无条件、零错误（Las Vegas）**算法，最坏期望时间 L_N[1/3, 105]、空间 L_N[1/3, 40]。
  意义：把 GNFS 的 L[1/3] 从「启发式」变成「定理」。**但常数 105 远大于 1.923，纯理论，无实践影响**；
  且是两周新的预印本，未经同行评审，谨慎对待。
- 《On the complexity formulae of the number field sieve and its variants》（DCC 2026-02）。
- ePrint 2026/560《High-Order Galois Automorphisms for TNFS Linear Algebra》（面向有限域 DLP，非整数分解，但同源）。
- 相邻的数论工具：《Finding Integer Roots of Polynomials in Nearly Optimal Time》（arXiv 2611.04730, 2026-11-03，确定性 Õ(nb) 求 Z[x] 的全部整数根）、
  《Deterministic Polynomial Factorization over Prime Fields》（2026-10-04）。这两者**不破 RSA**，但会改善 Coppersmith 与 GNFS 平方根步的实现基础。

**判断**：这一支数学上已高度成熟，除非把 α 从 1/3 降下去（无人知道怎么做），否则只有常数与工程空间。

---

## 5. 第三梯队（相对冷，但值得知道）

- **特殊形式数**：p−1 / p+1 光滑（Pollard p−1、Williams p+1）、p≈q（Fermat）、不平衡模数（ECM）。
  只在**自研密钥生成器**上有效，是「弱密钥检测器」而非通用攻击。
- **共享素数 / GCD 批量扫描**：统计数论 + 大规模爬取，2012 年 1270 万密钥中 0.2% 可一键分解。
- **代数数论本体**：类群、二次型。arXiv 2409.03486（2024）用连分数 + 二次型 + Gauss 复合提出新分解算法；
  Stange 2023 用「模 n 的乘法关系 / index calculus 风格」给出亚指数分解——都是**方法论探索**，暂时打不过 GNFS。
- **格论本体**：LLL/BKZ/SVP 的算法与实现加速，是所有格攻击的公共基础设施。

---

## 6. 如果你要在这里做研究：5 个可下手的点

按「可验证 + 有增量 + 不需要超算」排序：

### ① 复现并压榨小私钥攻击的实践界（最推荐入门）
- 目标：在 1024-bit 模数上复现 d ≤ N^0.285（DCC 2023），再尝试把 ePrint 2024/1331 的参数选择与「连分数预筛 + 格」混合。
- 产出：一张 (d 的位数 × 格维度 × 时间) 的实测曲线，比论文里的渐近估计更有说服力。
- 工具：SageMath + fplll / flatter；格维度通常 50–300，GPU 化的 LLL 有真实加速空间。

### ② 多变量 Coppersmith 的「子格选择」自动化
- Boneh–Durfee 的关键一步是「删掉无用的多项式得到子格」。目前这是**手艺**，不是算法。
- 目标：把「哪些多项式该留」形式化成组合优化（或直接用搜索/学习），量化它能推多远。
- 这是该领域公认的富矿：**多变量没有最优性定理**。

### ③ 把 Hittmeir 的「私钥筛」推广到 PKE / 隐式分解
- 2026-11 的新工具，只在短篇里验证过；推广到「已知 d 的部分比特」「两模数共享比特」是自然下一步。

### ④ 侧信道 × 格：指数盲化下的 PKE
- 现实系统为了抗侧信道会加盲化，而 Cybersecurity 2024 证明盲化**改变了可攻击的参数空间**。
- 目标：把「盲化参数 → 可攻击 d 上界」画成相图，给工程选参用。

### ⑤ 理论：L[1/3] 无条件化的常数优化 / α 能否下降
- 2026-11 的无条件 L[1/3,105] 是把「启发式」换成「证明」的第一步；
- 真正的圣杯仍是 α < 1/3，或证明 α = 1/3 是下界（后者在解析数论上有工具：光滑数分布的下界）。

---

## 7. 开放问题清单（可写进 proposal 的）

1. Boneh–Durfee 猜想的 **d < N^0.5** 是否可达？多变量小根问题的真实复杂度是什么？
2. 多变量 Coppersmith 是否存在类似 capacity theory 的**最优性屏障**？如果没有，能推多远？
3. 「部分信息」类攻击的统一框架：PKE、implicit factoring、small-d 是否只是同一个格问题的不同投影？
4. GNFS 的光滑性启发式能否无条件化且保持 α = 1/3 与小常数？（2026 结果只做到常数 105）
5. 格约化算法（BKZ/G6K）的**内存-时间**前沿能否再推一个数量级？这对 RSA 弱密钥与 PQC 同时生效。

---

## 8. 跟踪渠道

- **ePrint**：https://eprint.iacr.org/ （搜 `RSA`、`Coppersmith`、`lattice`、`partial key exposure`）
- **arXiv math.NT / cs.CR**：https://arxiv.org/list/math.NT/recent
- **整数分解记录**：https://members.loria.fr/PZimmermann/records/factor.html
- **CADO-NFS**：https://gitlab.inria.fr/cado-nfs/cado-nfs （2026 记录的直接基座）
- **RSA numbers 状态**：https://en.wikipedia.org/wiki/RSA_numbers

---

## 9. 参考文献（2023–2026，按主题）

**GNFS / 记录**
- Lu, E.《Factoring RSA-260》Cognition, 2026-09-09. https://cognition.com/blog/factoring-rsa-260
- Balaji, A.《RSA-270》2026-11-18. https://www.adithyabalaji.com/posts/rsa-270/
- Thomé, E. 大尺度计算记录综述（NIST crypto club 2024）：ia.cr/2020/697、arXiv:2007.02730
- Zimmermann, P. Integer Factoring Records. https://members.loria.fr/PZimmermann/records/factor.html
- 《On the complexity formulae of the number field sieve and its variants》DCC, 2026-02. doi:10.1007/s10623-025-01788-5
- 《Unconditional Integer Factorization in Time L_N[1/3, O(1)]》2026-11-25. https://www.alphaxiv.org/abs/2611.unconditional-integer-factorization

**小私钥 / Coppersmith / 格**
- Boneh & Durfee, CRYPTO 1999: d < N^0.292. https://crypto.stanford.edu/~dabo/pubs/abstracts/lowRSAexp.html
- 《Practical Small Private Exponent Attacks against RSA》ePrint 2024/1331. https://eprint.iacr.org/2024/1331
- 《Practical attacks on small private exponent RSA: new records and new insights》DCC 2023. doi:10.1007/s10623-023-01295-5
- 《Improving RSA Cryptanalysis: Combining Continued Fractions and Coppersmith's Techniques》Springer 2025. doi:10.1007/978-981-96-9101-2_24
- 《A note on the analysis of Herrmann–May lattices for small exponent RSA》Sci Rep 2025. doi:10.1038/s41598-025-10019-9
- Urroz, J.《A new attack to RSA with small private exponent and partial information》ePrint 2026/1295 / arXiv:2606.24717
- Zheng, M. 等《A Hybrid Attack on Small Private Exponent RSA via Continued Fractions and Lattices》2026
- Hittmeir, M.《Private key sieves for improved attacks on RSA》arXiv:2611.06427

**部分密钥泄露 / 隐式分解**
- 《Small Public Exponent Brings More: Improved Partial Key Exposure Attacks against RSA》CiC 1(3), 2024. doi:10.62056/ahjbhey6b
- 《New partial key exposure attacks on RSA with additive exponent blinding》Cybersecurity, 2024-09. doi:10.1186/s42400-024-00214-y
- 《An optimal bound for factoring unbalanced RSA moduli via Generalized Implicit Factorization》J Supercomputing 2024. doi:10.1007/s11227-024-06478-y
- 《A New Attack on an RSA Variant with Primes Sharing Most Significant Bits》LNCS 2026. doi:10.1007/978-3-032-31130-6_13

**理论 / 屏障 / 相邻工具**
- Chinburg, Hemenway, Heninger, Scherr《Cryptographic applications of capacity theory》ePrint 2016/869 —— 单变量 Coppersmith 的 N^{1/d} 最优性
- Feng, Y. & Nir, I.《Finding Integer Roots of Polynomials in Nearly Optimal Time》arXiv:2611.04730
- 《Deterministic Polynomial Factorization over Prime Fields》2026-10-04
- Stange, K.《Factoring using multiplicative relations modulo n》Math. Cryptology, 2023
- 《Integer Factorization via Continued Fractions and Quadratic Forms》arXiv:2409.03486
- 《AH-BKZ: A Lattice Reduction Algorithm with Asynchronous Hybrid Processing》ePrint 2026/1876

---

*本笔记的信息以 2026-12-07 可检索到的公开资料为准；2026 年新预印本（无条件 L[1/3]、整数根求解）均未经同行评审。*