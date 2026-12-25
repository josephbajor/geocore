# Operation chains against OpenCascade

Recipes of several modelling steps, run at the facade by `tests/chain/mod.rs`
(in the `cli` test target). The language is described in
`examples/chain_runner/recipe.rs`.

- `recipes.txt`: hand-made constructions, then generated recipes (from
  `chain_recipes.py`, then from `chain_recipes_extended.py`: unequal
  chamfers, drafted and two-sided extrusions, walls, many-tool Booleans, and
  from `chain_recipes_local.py`: deleted faces, moved and drafted features
  with their fillets, shells whose walls meet, STEP re-import as a step).
  `reference.tsv` holds what OpenCascade 8 measured at each step. The test
  asserts the exact number of steps in every class; none may be wrong.
  Rows ending in `WRONG unreadable` are right bodies whose STEP file the
  kernel does not read back; the test counts them (cause: see `wrong.txt`).
  A step with the prefix `pending` is valid but refused today; it never
  advances its chain. When the kernel builds it rightly the test fails and
  names it: drop the prefix and pin again.
- `wrong.txt`: shortest recipes that are wrong today, with the module they
  implicate. `wrong.tsv` has the right values. Steps that must be refused
  carry the prefix `refuse`. When one is fixed the test fails: move the recipe
  to `recipes.txt` and pin again.

- `slow.txt`: a refusal that takes 0.8 s in release. No test runs it.

The generated recipes are thinned (`chain_campaign.py --thin 8`): recipes named
by hand or with a `pending` step stay (four slow ones with such a step are
out); of the others, taken cheapest first
by processor time, one stays if it takes under 0.06 s in release and a step of
it has an outcome (step kind, class, refusal) that fewer than eight recipes kept
so far have. Chains that began to run through when the Boolean took
intersection curves stay as well if they take under 0.5 s, because a step's
class does not tell such edges from others; 70 slower ones are left out. The last step of `s5016_rational_m`, a refused shell of 1.5 s, is cut. The full
campaign, not this test, is where every generated recipe runs.

Values come from OpenCascade; shells of a body made of a base less tools from
its inset base less its grown tools (`chain_local.py`), which gives the closed
forms of `shell-open-pocket-floor` (`V = 11520`, `A = 11712`) and
`shell-pocket-near-wall` (`V = 32000 - 350π - 12288 + 972π`), where its own
shell operation does not. The last row of `chamfer-past-corner-of-end-wall`,
which OpenCascade fails, is `V = 56680 - 45 - 1/6`: its Boolean with the
chamfer's prism cut from the boss first.

## Regenerating

    P=$HOME/.local/share/geocore-oracle/occt-python
    D=scripts/oracle/occt; T=<scratch directory on disk>
    cargo build --release -p kernel-lifecycle --example chain_runner
    ulimit -v 12000000
    $P $D/chain_recipes.py 2000 300 > $T/r.txt
    python3 $D/chain_campaign.py $T/r.txt $T/r.tsv \
        --runner target/release/examples/chain_runner --occt $P --work $T/w
    # the same for $P $D/chain_recipes_extended.py 5000 300
    # and for      $P $D/chain_recipes_local.py 7000 160
    python3 $D/chain_campaign.py --summary $T/r.tsv
    python3 $D/chain_campaign.py $T/r.txt $T/r.tsv --choose COUNT --max-faces N
    # recipes.txt with the chosen ones appended, run again to T/all.tsv, then
    python3 $D/chain_campaign.py $T/all.txt $T/all.tsv --thin 8 \
        --runner target/release/examples/chain_runner > recipes.txt
    python3 $D/chain_campaign.py recipes.txt reference.tsv --pin \
        --runner target/release/examples/chain_runner --occt $P --work $T/w

`--cache DIRECTORY` keeps OpenCascade's answers between runs; delete it when
`chain_reference.py`, `chain_rolling.py` or `chain_local.py` changes.

After pinning, restore that row of `reference.tsv` by hand.
