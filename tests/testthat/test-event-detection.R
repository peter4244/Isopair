# Tests for event detection and reconstruction (126 pairs)
#
# Ported from scripts/tests/run_tests.R
# Each pair: detect events -> reconstruct -> verify PASS

test_that("all 126 test pairs reconstruct correctly", {
  # Process each pair
  n_pairs <- nrow(test_pairs_raw)
  results <- character(n_pairs)
  reasons <- character(n_pairs)

  for (i in seq_len(n_pairs)) {
    pair <- test_pairs_raw[i, ]

    ref_exons <- test_exons[test_exons$gene_id == pair$gene_id &
                            test_exons$isoform_id == pair$isoform_A, ]
    comp_exons <- test_exons[test_exons$gene_id == pair$gene_id &
                             test_exons$isoform_id == pair$isoform_B, ]

    if (nrow(ref_exons) == 0 || nrow(comp_exons) == 0) {
      results[i] <- "ERROR"
      reasons[i] <- "Missing exons"
      next
    }

    gene_strand <- unique(ref_exons$strand)[1]

    result <- tryCatch({
      events <- detectEvents(
        ref_exons, comp_exons,
        pair$gene_id, pair$isoform_A, pair$isoform_B, gene_strand
      )

      if (nrow(events) == 0) {
        vr <- verifyReconstruction(ref_exons, comp_exons, gene_strand)
        list(status = vr$status, reason = vr$reason)
      } else {
        comp_for_recon <- comp_exons[, c("chr", "exon_start", "exon_end",
                                          "strand", "gene_id",
                                          "transcript_id")]
        reconstructed <- reconstructReference(comp_for_recon, events)

        if (nrow(reconstructed) == 0) {
          list(status = "FAIL", reason = "Reconstruction produced 0 exons")
        } else {
          vr <- verifyReconstruction(ref_exons, reconstructed, gene_strand)
          list(status = vr$status, reason = vr$reason)
        }
      }
    }, error = function(e) {
      list(status = "ERROR", reason = paste0("Exception: ", e$message))
    })

    results[i] <- result$status
    reasons[i] <- result$reason
  }

  # Report failures
  failures <- which(results != "PASS")
  if (length(failures) > 0) {
    fail_msgs <- vapply(failures, function(i) {
      sprintf("  [%s] %s: %s vs %s -- %s",
              results[i], test_pairs_raw$gene_id[i],
              test_pairs_raw$isoform_A[i], test_pairs_raw$isoform_B[i],
              reasons[i])
    }, character(1))
    fail(paste(c(sprintf("%d/%d pairs failed:", length(failures), n_pairs),
                 fail_msgs), collapse = "\n"))
  }

  expect_equal(sum(results == "PASS"), n_pairs)
})

# Individual pair tests for key event types
test_that("basic SE detection works", {
  pair <- test_pairs_raw[test_pairs_raw$gene_id == "TEST_SE_Basic", ]
  if (nrow(pair) == 0) skip("TEST_SE_Basic not in pairs")

  ref_exons <- test_exons[test_exons$gene_id == pair$gene_id[1] &
                          test_exons$isoform_id == pair$isoform_A[1], ]
  comp_exons <- test_exons[test_exons$gene_id == pair$gene_id[1] &
                           test_exons$isoform_id == pair$isoform_B[1], ]

  events <- detectEvents(ref_exons, comp_exons,
                         pair$gene_id[1], pair$isoform_A[1],
                         pair$isoform_B[1], unique(ref_exons$strand)[1])

  expect_true("SE" %in% events$event_type)
})

test_that("basic IR detection works", {
  pair <- test_pairs_raw[test_pairs_raw$gene_id == "TEST_IR_Basic", ]
  if (nrow(pair) == 0) skip("TEST_IR_Basic not in pairs")

  ref_exons <- test_exons[test_exons$gene_id == pair$gene_id[1] &
                          test_exons$isoform_id == pair$isoform_A[1], ]
  comp_exons <- test_exons[test_exons$gene_id == pair$gene_id[1] &
                           test_exons$isoform_id == pair$isoform_B[1], ]

  events <- detectEvents(ref_exons, comp_exons,
                         pair$gene_id[1], pair$isoform_A[1],
                         pair$isoform_B[1], unique(ref_exons$strand)[1])

  ir_types <- c("IR", "IR_diff_5", "IR_diff_3", "IR_diff_5_3")
  expect_true(any(events$event_type %in% ir_types))
})

test_that("multi-event detection works", {
  pair <- test_pairs_raw[test_pairs_raw$gene_id == "TEST_MultiEvent", ]
  if (nrow(pair) == 0) skip("TEST_MultiEvent not in pairs")

  ref_exons <- test_exons[test_exons$gene_id == pair$gene_id[1] &
                          test_exons$isoform_id == pair$isoform_A[1], ]
  comp_exons <- test_exons[test_exons$gene_id == pair$gene_id[1] &
                           test_exons$isoform_id == pair$isoform_B[1], ]

  events <- detectEvents(ref_exons, comp_exons,
                         pair$gene_id[1], pair$isoform_A[1],
                         pair$isoform_B[1], unique(ref_exons$strand)[1])

  expect_gt(nrow(events), 1)
})

# splice_site_threshold: Inf removes the Partial_IR category ----------------

.boundaryEventsAllPairs <- function(threshold) {
  out <- lapply(seq_len(nrow(test_pairs_raw)), function(i) {
    p <- test_pairs_raw[i, ]
    r <- test_exons[test_exons$gene_id == p$gene_id &
                    test_exons$isoform_id == p$isoform_A, ]
    cmp <- test_exons[test_exons$gene_id == p$gene_id &
                      test_exons$isoform_id == p$isoform_B, ]
    s <- unique(r$strand)[1]
    ev <- detectEvents(r, cmp, p$gene_id, p$isoform_A, p$isoform_B, s,
                       splice_site_threshold = threshold)
    status <- if (nrow(ev) == 0) {
      verifyReconstruction(r, cmp, s)$status
    } else {
      rec <- reconstructReference(
        cmp[, c("chr", "exon_start", "exon_end", "strand", "gene_id",
                "transcript_id")], ev)
      verifyReconstruction(r, rec, s)$status
    }
    list(events = ev, status = status)
  })
  list(events = dplyr::bind_rows(lapply(out, `[[`, "events")),
       status = vapply(out, `[[`, character(1), "status"))
}

test_that("splice_site_threshold = Inf relabels Partial_IR as A5SS/A3SS", {
  default <- .boundaryEventsAllPairs(100L)
  no_pir <- .boundaryEventsAllPairs(Inf)

  # The test set contains Partial_IR events at the default threshold
  expect_gt(sum(grepl("^Partial_IR", default$events$event_type)), 0)
  # ...and none at Inf
  expect_equal(sum(grepl("^Partial_IR", no_pir$events$event_type)), 0)

  # Same boundary events, relabelled: 5' and 3' totals are preserved
  five <- c("A5SS", "Partial_IR_5"); three <- c("A3SS", "Partial_IR_3")
  expect_equal(sum(no_pir$events$event_type == "A5SS"),
               sum(default$events$event_type %in% five))
  expect_equal(sum(no_pir$events$event_type == "A3SS"),
               sum(default$events$event_type %in% three))
  # Other event types are unchanged
  other <- function(e) sort(e$event_type[!e$event_type %in% c(five, three)])
  expect_equal(other(no_pir$events), other(default$events))

  # Reconstruction still succeeds for every pair
  expect_true(all(no_pir$status == "PASS"))
})

test_that("splice_site_threshold moves the A5SS / Partial_IR_5 cut-off", {
  ref <- data.frame(chr = "chr1", exon_start = c(100L, 500L, 900L),
                    exon_end = c(200L, 600L, 1000L), strand = "+",
                    gene_id = "g", transcript_id = "ref")
  # Comparator's first exon donor extended by 150 bp
  cmp <- ref; cmp$exon_end[1] <- 350L; cmp$transcript_id <- "cmp"
  type_at <- function(thr) {
    ev <- detectEvents(ref, cmp, "g", "ref", "cmp", "+",
                       splice_site_threshold = thr)
    ev$event_type[ev$event_type %in% c("A5SS", "Partial_IR_5")]
  }
  expect_equal(type_at(100L), "Partial_IR_5")
  expect_equal(type_at(151L), "A5SS")
  expect_equal(type_at(150L), "Partial_IR_5")
  expect_equal(type_at(Inf), "A5SS")
})

test_that("splice_site_threshold is validated", {
  ref <- data.frame(chr = "chr1", exon_start = 100L, exon_end = 200L,
                    strand = "+", gene_id = "g", transcript_id = "ref")
  for (bad in list(0, -5, NA_real_, c(50, 100), "100")) {
    expect_error(detectEvents(ref, ref, "g", "ref", "ref", "+",
                              splice_site_threshold = bad),
                 "splice_site_threshold")
  }
})

# Mutually exclusive exons ---------------------------------------------------

.mxeExons <- function(starts, ends, id) {
  data.frame(chr = "chr1", exon_start = as.integer(starts),
             exon_end = as.integer(ends), strand = "+", gene_id = "g",
             transcript_id = id)
}

test_that("an SE LOSS and SE GAIN with nothing between them are flagged MXE", {
  ref <- .mxeExons(c(100, 300, 700), c(200, 400, 800), "ref")
  cmp <- .mxeExons(c(100, 500, 700), c(200, 600, 800), "cmp")
  ev <- detectEvents(ref, cmp, "g", "ref", "cmp", "+")
  se <- ev[ev$event_type == "SE", ]
  expect_equal(nrow(se), 2L)
  expect_setequal(se$direction, c("LOSS", "GAIN"))
  expect_equal(se$mxe_id, c(1L, 1L))
  expect_true(all(is.na(ev$mxe_id[ev$event_type != "SE"])))

  ev2 <- detectEvents(ref, cmp, "g", "ref", "cmp", "+", mxe_as_event = TRUE)
  expect_equal(sum(ev2$event_type == "MXE"), 2L)
  expect_equal(sum(ev2$event_type == "SE"), 0L)
  expect_setequal(ev2$direction[ev2$event_type == "MXE"], c("LOSS", "GAIN"))

  for (e in list(ev, ev2)) {
    rec <- reconstructReference(cmp, e)
    expect_equal(verifyReconstruction(ref, rec, "+")$status, "PASS")
  }
})

test_that("an exon between the two SE exons means no MXE", {
  ref <- .mxeExons(c(100, 300, 450, 700), c(200, 400, 470, 800), "ref")
  cmp <- .mxeExons(c(100, 450, 500, 700), c(200, 470, 600, 800), "cmp")
  ev <- detectEvents(ref, cmp, "g", "ref", "cmp", "+", mxe_as_event = TRUE)
  expect_equal(sum(ev$event_type == "SE"), 2L)
  expect_true(all(is.na(ev$mxe_id)))
})

test_that("MXE detection works on the minus strand", {
  ref <- .mxeExons(c(100, 300, 700), c(200, 400, 800), "ref"); ref$strand <- "-"
  cmp <- .mxeExons(c(100, 500, 700), c(200, 600, 800), "cmp"); cmp$strand <- "-"
  ev <- detectEvents(ref, cmp, "g", "ref", "cmp", "-", mxe_as_event = TRUE)
  expect_equal(sum(ev$event_type == "MXE"), 2L)
  rec <- reconstructReference(cmp, ev)
  expect_equal(verifyReconstruction(ref, rec, "-")$status, "PASS")
})

test_that("mxe_as_event keeps every test pair reconstructable", {
  for (i in seq_len(nrow(test_pairs_raw))) {
    p <- test_pairs_raw[i, ]
    r <- test_exons[test_exons$gene_id == p$gene_id &
                    test_exons$isoform_id == p$isoform_A, ]
    cmp <- test_exons[test_exons$gene_id == p$gene_id &
                      test_exons$isoform_id == p$isoform_B, ]
    s <- unique(r$strand)[1]
    ev <- detectEvents(r, cmp, p$gene_id, p$isoform_A, p$isoform_B, s,
                       mxe_as_event = TRUE)
    if (nrow(ev) == 0) next
    rec <- reconstructReference(
      cmp[, c("chr", "exon_start", "exon_end", "strand", "gene_id",
              "transcript_id")], ev)
    expect_equal(verifyReconstruction(r, rec, s)$status, "PASS",
                 info = paste(p$isoform_A, p$isoform_B))
  }
})

test_that("mxe_as_event is validated", {
  ref <- .mxeExons(100, 200, "ref")
  for (bad in list(NA, "yes", c(TRUE, FALSE), 1)) {
    expect_error(detectEvents(ref, ref, "g", "ref", "ref", "+",
                              mxe_as_event = bad), "mxe_as_event")
  }
})
