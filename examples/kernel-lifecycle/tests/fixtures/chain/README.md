# Operation chains against OpenCascade

Recipes of several modelling steps, run at the facade by `tests/chain/mod.rs`
(in the `cli` test target). The language is described in
`examples/chain_runner/recipe.rs`.

- `recipes.txt`: hand-made constructions, then generated recipes (from
  `chain_recipes.py`, then from `chain_recipes_extended.py`: unequal
  chamfers, drafted and two-sided extrusions, walls, many-tool Booleans).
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

Values come from OpenCascade, except the last rows of these three:

- `shell-open-pocket-floor`, which OpenCascade returns unchanged:
  `V = 32000 - 3200 - (36² 16 - 24² 6) = 11520`, `A = 6640 + 5072`,
  `z = -1920 / 11520`.
- `shell-pocket-near-wall`, whose cavity OpenCascade lets cross itself:
  the hole's wall stands on the bottom, a ring `(32² - 81π) 12` is left,
  `V = 32000 - 350π - 12288 + 972π`, `z = -1050π / V`.
- `chamfer-past-corner-of-end-wall`, which OpenCascade fails:
  `V = 56680 - 45 - 1/6`; the row is its Boolean with the chamfer's prism cut
  from the boss first.

## Regenerating

    P=$HOME/.local/share/geocore-oracle/occt-python
    D=scripts/oracle/occt; T=<scratch directory on disk>
    cargo build --release -p kernel-lifecycle --example chain_runner
    ulimit -v 12000000
    $P $D/chain_recipes.py 2000 300 > $T/r.txt
    python3 $D/chain_campaign.py $T/r.txt $T/r.tsv \
        --runner target/release/examples/chain_runner --occt $P --work $T/w
    # the same for $P $D/chain_recipes_extended.py 5000 300
    python3 $D/chain_campaign.py --summary $T/r.tsv
    python3 $D/chain_campaign.py $T/r.txt $T/r.tsv --choose COUNT --max-faces N
    python3 $D/chain_campaign.py recipes.txt reference.tsv --pin \
        --runner target/release/examples/chain_runner --occt $P --work $T/w

After pinning, restore those three rows (all in `reference.tsv`) by hand.
