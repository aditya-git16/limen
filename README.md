# limen

Predicting which sheath forms at a strongly electron-emitting surface in a plasma.

## The problem

When a surface emits more electrons than the plasma can carry away, two different sheaths can satisfy the same current balance:

- **Space-charge-limited (SCL):** a potential dip forms in front of the surface and reflects the excess electrons.
- **Inverse:** the surface floats above the plasma potential, with no dip, and ions are repelled.

What decides between them is an open question: [PC-001760](https://openrsi.foundation/openrsi-physics/commons/p/PC-001760/) in the OpenRSI Physics Commons.

## The idea

Slow ions created inside the SCL dip get trapped there. If they build up faster than they escape, their charge fills the dip and the sheath collapses to the inverse state. The inverse sheath has no dip to trap ions, so the transition may be hysteretic.

## Scope

Derive a dimensionless selection criterion and test it with a 1D kinetic (PIC-MCC) model, mapping the SCL, inverse, bistable and oscillatory regimes against:

- emission strength
- ion production in the dip
- ion escape and boundary geometry

## Roadmap

- [ ] 1D Poisson solver
- [ ] Collisionless PIC core
- [ ] Emitting floating wall
- [ ] Charge-exchange collisions and ion loss
- [ ] Phase diagram and comparison with published results

Each stage is checked against known analytical limits before the next one begins.

## Status

Early stage. No solver code or results yet.
