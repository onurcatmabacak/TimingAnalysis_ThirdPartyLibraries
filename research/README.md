# Research sidecar: physics-intern

The deterministic pipeline answers “what do the tools measure on this light
curve?”.  It does not derive new statistics, audit a method's assumptions, or
synthesise a literature argument.  For those questions this repository has an
optional sidecar built on the local
physics-intern (local clone at `/home/onur/Documents/physics-intern`) installation
(`/home/onur/Documents/physics-intern`).

`physics-intern` is a multi-agent scaffolding for autonomous research: a
surveyor maps the problem, a planner writes a strategy, researchers derive and
verify, and a formatter writes `ANSWER.md`.  It is deliberately **not** wired
into `pipeline/run_tools.py`: a QPO number must come from a reproducible code
path, not from an LLM.

## When to use it

- audit a derivation (PSD likelihood, false-alarm probability, rms
  normalisation);
- compare two method papers and extract their assumptions;
- draft a “why this method is valid for this dataset” note;
- challenge a result before adding it to `docs/RESULTS.md`.

## Run

```bash
# show the command without running
python pipeline/research_query.py --dry-run

# a bounded run (model/API key from research/config.deepseek.yaml)
python pipeline/research_query.py \
  --problem research/qpo_method_audit.yaml \
  --workspace work/research/qpo_method_audit \
  --max-iterations 8 --max-total-output-tokens 60000
```

The wrapper calls the physics-intern venv, passes the problem YAML and the
budget flags, and copies `ANSWER.md` to `docs/research/<name>.md` if it exists.

## Configuration

`research/config.deepseek.yaml`:

```yaml
model: deepseek-v4-pro
verify_model: deepseek-v4-pro
max_iterations: 2
max_total_output_tokens: 12000
max_wall_seconds: 240
max_cost_usd: 0.50
```

The key and base URL come from the environment used by physics-intern
(`OPENAI_API_KEY`, `OPENAI_BASE_URL`).  The `deepseek-v4-pro` provider reads
those variables.  A full audit needs more than two iterations; start with a
small budget and inspect the workspace before increasing it.

## Outputs

- `ANSWER.md` — the formatted answer, copied into `docs/research/`;
- `RESEARCH_STATE.md` — the structured state (problem, evidence, strategy);
- `RESEARCH_GRAPH.json` — the dependency graph;
- `VERIFICATION.md` — the formal evaluation (if an answer template exists).

The committed [`docs/research/physics_intern_audit.md`](../docs/research/physics_intern_audit.md)
is the surveyor/planner output from a bounded run.  It is labelled as a plan,
not a result.
