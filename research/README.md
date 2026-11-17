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

# a bounded run (model/API key from research/config.deepseek-flash.yaml)
python pipeline/research_query.py \
  --problem research/qpo_method_audit.yaml \
  --workspace work/research/qpo_method_audit \
  --max-iterations 8 --max-total-output-tokens 60000
```

The wrapper calls the physics-intern venv, passes the problem YAML and the
budget flags, and copies `ANSWER.md` to `docs/research/<name>.md` if it exists.

## Configuration

`research/config.deepseek-flash.yaml`:

```yaml
model: deepseek-flash
verify_model: deepseek-flash
max_iterations: 8
max_total_output_tokens: 60000
max_wall_seconds: 1200
max_cost_usd: 1.0
```

The key and base URL come from the environment used by physics-intern
(`OPENAI_API_KEY`, `OPENAI_BASE_URL`).  The `deepseek` provider reads
those variables.  The committed run used 8 iterations and a 60k output-token
budget; increase them only if the formatter has not produced `ANSWER.md`.

## Outputs

- `ANSWER.md` — the formatted answer, copied into `docs/research/physics_intern_answer.md`;
- `RESEARCH_STATE.md` — the structured state (problem, evidence, strategy);
- `RESEARCH_GRAPH.json` — the dependency graph;
- `VERIFICATION.md` — the formal evaluation (if an answer template exists).

The committed [`docs/research/physics_intern_audit.md`](../docs/research/physics_intern_audit.md)
is the surveyor/planner output from a bounded run.  The production audit answer
is [`docs/research/physics_intern_production_answer.md`](../docs/research/physics_intern_production_answer.md);
both are labelled as research notes, not results.
