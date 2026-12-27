import Lake
open Lake DSL

package pitchfork where
  leanOptions := #[⟨`autoImplicit, false⟩]

@[default_target] lean_lib Pitchfork
