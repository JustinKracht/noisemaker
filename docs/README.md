# Methods guide and proofs

Download and open [the methods guide](noisemaker-methods.html) in a modern browser. The figures, equations, and calculator work offline.

The [Lean proofs](lean/NoisemakerML.lean) accompany the fixed population derivations. The [verification notes](lean/README.md) list the assumptions and give the commands for rechecking the proofs.

To regenerate the HTML, install Pandoc 3.10, Python 3, and R with ggplot2. From the repository root, run:

```sh
sh docs/guide-source/build.sh
```

The guide uses [the archived simulation results](../studies/) and the included release WB validation CSV. Rebuilding the guide uses those files, so it does not repeat the simulations.
