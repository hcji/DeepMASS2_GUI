# model/ — 模型资产

| 文件 | 必需性 | 说明 |
|---|---|---|
| `Ms2Vec_allGNPSpositive.hdf5` + `.wv.vectors.npy` + `.syn1neg.npy` | 必需 | 正模式 Spec2Vec 词向量 |
| `Ms2Vec_allGNPSnegative.hdf5` + `.wv.vectors.npy` + `.syn1neg.npy` | 必需 | 负模式 Spec2Vec 词向量 |
| `llm/qwen2.5-1.5b-instruct-q4_k_m.gguf` | 可选（约 1.04 GB） | 机制解释 Agent 的本地改写模型 |

没有 LLM 时 `explain` 仍返回确定性的四段草稿，并标记 `available=false`。
需要恢复模型时：

```bat
python scripts\fetch_llm_model.py
```

或从已有模型目录复制：

```bat
copy <已有模型目录>\qwen2.5-1.5b-instruct-q4_k_m.gguf model\llm\
```

如只需鉴定/谱图匹配，可删除 `model/llm/` 以节省约 1 GB。
