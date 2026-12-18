test_that("row letters become 1-based indices, including two-letter rows", {
  expect_equal(.chime_row_index(c("A", "H", "P", "Z", "AA", "AF")), c(1L, 8L, 16L, 26L, 27L, 32L))
  expect_true(is.na(.chime_row_index("A1")))
})

grid <- function(n_rows, n_cols) {
  rows <- if (n_rows <= 26) LETTERS[seq_len(n_rows)] else
    c(LETTERS, paste0("A", LETTERS))[seq_len(n_rows)]
  expand.grid(Row = rows, Col = seq_len(n_cols), stringsAsFactors = FALSE)
}

test_that("the plate format is the smallest standard one holding every well", {
  expect_equal(.chime_plate_dims(grid(8, 12)$Row, grid(8, 12)$Col), c(n_rows = 8L, n_cols = 12L))
  expect_equal(.chime_plate_dims(grid(16, 24)$Row, grid(16, 24)$Col), c(n_rows = 16L, n_cols = 24L))
  expect_equal(.chime_plate_dims(grid(32, 48)$Row, grid(32, 48)$Col), c(n_rows = 32L, n_cols = 48L))
})

test_that("a layout with wells missing still gets its true format", {
  # a 384-well plate whose last row and column were never read
  g <- grid(16, 24)
  g <- g[g$Row != "P" & g$Col != 24, ]
  expect_equal(.chime_plate_dims(g$Row, g$Col), c(n_rows = 16L, n_cols = 24L))
  # row O is not an edge row of a 384-well plate, even though it is the last one present
  expect_false(any(.chime_is_edge(g$Row, g$Col)[g$Row == "O" & g$Col == 12]))
})

test_that("edges follow the plate's own format", {
  g96 <- grid(8, 12)
  e96 <- .chime_is_edge(g96$Row, g96$Col)
  expect_equal(sum(e96), 8 * 12 - 6 * 10)
  expect_true(all(e96[g96$Row == "H"]))        # H is an edge row of a 96-well plate
  expect_true(all(e96[g96$Col == 12]))

  g384 <- grid(16, 24)
  e384 <- .chime_is_edge(g384$Row, g384$Col)
  expect_equal(sum(e384), 16 * 24 - 14 * 22)
  expect_false(any(e384[g384$Row == "H" & !g384$Col %in% c(1, 24)]))  # H is interior on 384
})

test_that("mixed plate formats in one table each get their own edges", {
  g <- rbind(data.frame(Plate_ID = "p96", grid(8, 12)),
             data.frame(Plate_ID = "p384", grid(16, 24)))
  f <- .chime_edge_flag(g$Plate_ID, g$Row, g$Col)
  expect_equal(f[g$Plate_ID == "p96" & g$Row == "H" & g$Col == 6], "Y")
  expect_equal(f[g$Plate_ID == "p384" & g$Row == "H" & g$Col == 6], "N")
  expect_setequal(unique(f), c("Y", "N"))
})

test_that("endpoint names and labels agree", {
  expect_true(all(.chime_quick_endpoints %in% names(.chime_endpoint_labels)))
  ch <- .chime_endpoint_choices(extra = c("Well type" = "Type"))
  expect_equal(unname(ch[["Growth AUC"]]), "Growth_AUC")
  expect_equal(unname(ch[["Well type"]]), "Type")
})
