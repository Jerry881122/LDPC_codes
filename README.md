## Directory structure
```
 --main
 |
 |------ config.h : setting the global parameter
 |
 |------ hmatrix.c : read the base matrix and return the H matrix
 |
 |------ gmatrix.c : get the generator matirx from H matrix
 |
 |------ AWGN.c : return the Gaussian Noise N(0,1)
 |
 |------ decoder.c : LDPC decoder
       |
       |------ FloodingDecoder()
       |
       |------ LayerDecoder() 

```


## LDPC
the parameter of this codes
> 1. Base matrix $16\times32$ with the identity size $21\times21$
> 2. $(N,K)=(32\times21,16\times21)$


## gmatrix.c
### 概念
我們已知道 **H** 矩陣, 所以可以用此來反推 **G** 矩陣為何，
可以將 **H** 矩陣化成 $H^{\prime} = [P|I_{n-k}]$
反推 **G** 矩陣為 $G = [I_k|P^t]$

### 演算法
所有運算都在 GF(2) 上：加法是 XOR, 我們需要在 H 矩陣上做 Gaussian elimination 使得右邊變成 identity


1. **複製 H 到 W**：解碼時還要用原本的 sparse H，所以只在副本上做高斯消去。
2. 找每個 row 的 pivot (即高斯消去的 1), 位置在 **(pivot_row, pivot_col)=(i, INFOLENGTH + i)**
    - 用 pivot 的那個 row 和其他的 row 做 row operation
    - 若目前的 row 沒有 pivot 則不斷往下找 (pivot_row ++), 直到找到 pivot 然後跟這行交換
3. **得到 W = [P | I]**。
4. **組出 G = [I | Pᵀ]**：
   - 左半是 k×k 單位矩陣：`G[i][i] = 1`。
   - 右半是 Pᵀ：`G[i][INFOLENGTH + j] = W[j][i]`（下標對調就是轉置）。


## AWGN.c 
回傳 variance 為 1 的 **normal distribution** ~ $N(0,1)$


## decoder.c
裡面包含兩種 BP decoding 方法, 且目前都是使用 min-sum 的近似
1. flooding decoding 
2. layer decoding



### flooding decoding