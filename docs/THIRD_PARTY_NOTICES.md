# Third-party notices

## Qwen2.5-1.5B-Instruct (optional, mechanism explanation)

`model/llm/qwen2.5-1.5b-instruct-q4_k_m.gguf` is a quantised copy of
[`Qwen/Qwen2.5-1.5B-Instruct`](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct),
licensed under the Apache License, Version 2.0. It runs locally through
[`llama-cpp-python`](https://github.com/abetlen/llama-cpp-python) (MIT). The
model only rephrases mechanism evidence computed by this project; it is optional
and can be removed without affecting identification or spectral matching.

## MSMine skill documents

`knowledge/skills/` contains the MSMine reference documents used as background
rules for the explanation agent. They describe algorithms and validation
results; no third-party training data is included.

## Python dependencies

See `requirements.txt`; the respective licenses of NumPy, pandas, SciPy,
scikit-learn, RDKit, matchms, ms_entropy, Spec2Vec, gensim, hnswlib, PyQt5,
matplotlib, Pillow and llama-cpp-python apply.
