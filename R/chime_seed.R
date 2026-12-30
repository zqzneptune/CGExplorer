# One way to set a seed inside a function.

# Sets the seed for the calling function and restores the caller's stream when
# that function exits. The generator kinds are pinned, so a seed gives the same
# numbers whatever RNGkind() the session (or a parallel worker) uses.
.chime_local_seed <- function(seed, envir = parent.frame()) {
  withr::local_seed(seed, .local_envir = envir, .rng_kind = "Mersenne-Twister",
                    .rng_normal_kind = "Inversion", .rng_sample_kind = "Rejection")
}
