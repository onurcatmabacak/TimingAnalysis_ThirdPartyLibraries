# PhysicsIntern run for the archival open problems

PhysicsIntern is installed at `/home/onur/Documents/physics-intern`.

## Model configuration

The default config uses Gemini + Claude.  The machine has a valid **DeepSeek**
key in `.bashrc` (`DEEPSEEK_API_KEY`, also exported as `OPENAI_API_KEY`).
PhysicsIntern's DeepSeek provider uses `OPENAI_API_KEY` and
`https://api.deepseek.com`.  Two runs are recorded in `research/`:

- `config.deepseek-pro.yaml` — **DeepSeek V4-Pro**, short two-iteration run;
- `config.deepseek-flash.yaml` / `config.deepseek-flash-long.yaml` —
  **DeepSeek V4.1 Flash** (`deepseek-flash`), the production run.

Working invocation (must source `.bashrc`); pass the model explicitly rather
than relying on a config default:

```bash
bash -ic 'cd ~/Documents/physics-intern && \
  .venv/bin/physics_intern problems/timing/archival_qpo_open.yaml \
  --model deepseek-flash'
```

The earlier short run used `--model deepseek-v4-pro`.

## Problem file

`problems/timing/archival_qpo_open.yaml` contains the open items U37–U43:
Aql burst event decoding, multi-file/time-base concatenation, state selection,
shift-and-add/twin Lorentzians, parallel tracks and the rms estimator.

## Merged memo

`docs/PHYSICS_INTERN_MERGED.md` combines the V4-Pro and V4.1-Flash one-shot
memos with a disagreement table and the repository validation.

## One-shot result

A one-shot run produced `/tmp/physics_oneshot.md` (21 KB).  Its main claim is
that the Aql burst is not missing and that the `E_125us_64M` `Event` word
decodes as PCU bits 0–2, anode 3–5, PHA 6–11, propane 12, xenon 13, VLE 14.

**This claim did not survive validation.**  Decoding the FS37 file with that
layout leaves only 34,188 of 3,540,912 events (10 c/s), with PCU 1 and 3 only.
The real FS37 `Event` layout is different (or the column is a 16-flag vector,
not a packed word).  The memo is therefore a hypothesis, not a confirmed
solution; Aql remains blocked.

## Status

- DeepSeek key/model: **works**.
- PhysicsIntern one-shot: **runs**.
- Aql burst: **still blocked**; the LLM bit layout is not validated.
- Remaining open items: U37, U38, U41, U43, plus the new multi-file time-base
  alignment bug.
