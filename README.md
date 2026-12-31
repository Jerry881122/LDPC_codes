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
1. Base matrix $16\times32$ 
    - with cyclic-shifted identity (circulant permutation),  大小 21×21
    - −1 代表 zero block
    - shift s 代表 identity 向右 cyclic shift s
    - QC-LDPC
2. $(N,K)=(32\times21,16\times21)$

## 執行程式 main.c
### 挑選使用的 decoder
```c
typedef enum{
    Flooding,
    Layer
} decoder_type;
decoder_type type = Layer;
```

### 編譯與執行
```bash
gcc main.c hmatrix.c gmatrix.c AWGN.c decoder.c -o main -lm
./main
```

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
1. flooding decoding : 處理完所有的 check node, 再更新所有的 variable node
2. layer decoding : 處理完部份的 check node (layer), 就更新 variable node

### flooding decoding
    loop{
        step1. VN to CN update
        stpe3. CN to VN update (min-sum)
        step2. update LLR and check if legal codeword (cH=0)
    }

- 用跟 H 大小相同的 matrix 進行操作, check node 的操作就是在 row 上作操作, variable node 的操作就是在 column 上操作
1. 做完 VN to CN, 目前 matrix 裡都是 VN-to-CN 的資訊
    - 目前的 decode LLR 扣掉這個 check node 本來的資訊, 避免重複計算
    - 所以第一次就只有 channel LLR 的資訊, 因 check node 沒東西
2. 做然 CN to VN, 目前 matrix 裡都是 CN-to-VN 的資訊 
    - check node 做類似 SPC 的操作, 跟 variable node 說你可能的結果為何
    - 實作用 min-sum
3. 計算 decoded 結果
    - 根據各個不同 check node 的意見和 channel 本身的結果, 算出 decoded LLR $(decoded_{llr} = channel_{llr}+\sum {CN2VN})$
    - 做 hard-decision 來確認 $cH^t=0$


### layer decoding
```
    Layer decoder, update llr information every Layer, Layer size normally use LAYERSIZE (QC-LDPC)
        
        iteration loop{
            layer loop{
                step1. VN to CN update
                step2. CN to VN update
                step3. update LLR
            }
            step3. check if legal codeword (cH=0)
        }
```
- 每個 layer 
    1. VN to CN, 以目前的 decoded LLR 進入, 但扣掉自己 check node 的資訊避免重複計算
    2. CN to VN, layer 裡的每個 row 都做 min-sum
    3. 計算 decoded 結果, 以目前 layer 的結果更新 decoded llr 的結果
        - $decoded_{llr} = (channel_{llr}+\sum {CN2VN}) - CN2VN_{layerOld} + CN2VN_{layerNew}$

- 全部的 layer 都算完, 完成一次 iteration 才 check decoded result
    - 因為 $decoded_{llr}$ 一直都帶這所有 reference 的意見 (包含 channel llr, 所有 check node), 所以直接用
    - 做 hard-decision 來確認 $cH^t=0$