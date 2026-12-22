# Methods guide and proofs

Read the [methods guide](https://justinkracht.github.io/noisemaker/methods.html)
on the package site or download the [standalone HTML](noisemaker-methods.html).
The equations and calculator work offline.

The [Lean proofs](lean/NoisemakerML.lean) accompany the fixed population derivations. The [verification notes](lean/README.md) list the assumptions and give the commands for rechecking the proofs.

To render the standalone HTML from [the guide source](../.github/methods.md),
install Pandoc and run the following from the repository root.

```sh
sh docs/guide-source/build.sh
```

The [simulation studies](../studies/) contain the full reports and archived
results.
