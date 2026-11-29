import LatinAsymptotics

/-!
# Axiom check

Run `lake env lean Check.lean` after `lake build`. Each line of the output must list exactly
`propext`, `Classical.choice`, `Quot.sound`.
-/

#print axioms LatinAsymptotics.mainStatement
#print axioms LatinAsymptotics.log_L_two_sided
#print axioms LatinAsymptotics.intercalate_log_bound
