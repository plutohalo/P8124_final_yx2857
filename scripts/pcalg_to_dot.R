# author: Enrico Roma
#
#
#===============================================================================
# CPDAG adjacency matrix -> Graphviz DOT (PC) ----------------------------------
#===============================================================================

#' Convert a pcalg PC CPDAG adjacency matrix to DOT
#'
#' Encoding assumed:
#'   A[i,j] = 1, A[j,i] = 1  -> undirected i -- j
#'   A[i,j] = 1, A[j,i] = 0  -> directed   i -> j
#'   A[i,j] = 0, A[j,i] = 1  -> directed   j -> i
#'   both 0                  -> no edge
#'
#' @param amat Square integer matrix (0/1) of a CPDAG; cols/rows named.
#' @param name DOT graph name (default "g").
#' @return DOT string.

cpdag_amat_to_dot <- function(amat, name = "g") {
  stopifnot(is.matrix(amat))
  V <- colnames(amat); if (is.null(V)) V <- as.character(seq_len(ncol(amat)))
  p <- ncol(amat)
  lines <- character()
  
  # Undirected
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    if (amat[i, j] == 1L && amat[j, i] == 1L) {
      lines <- c(lines, sprintf(' "%s" -> "%s" [dir=none]; ', V[i], V[j]))
    }
  }
  # Directed
  for (i in 1:p) for (j in 1:p) if (i != j) {
    if (amat[i, j] == 1L && amat[j, i] == 0L) {
      lines <- c(lines, sprintf(' "%s" -> "%s"; ', V[i], V[j]))
    }
  }
  
  paste0("digraph ", name, " {\n  node [shape=ellipse];\n",
         paste(lines, collapse = "\n"), "\n}")
}

#------------------------------------------------------------------------------
# PAG adjacency matrix -> Graphviz DOT (FCI)
#------------------------------------------------------------------------------

#' Convert a pcalg FCI PAG adjacency matrix to Graphviz DOT
#'
#' Codes: 0 = no edge, 1 = "o" (circle), 2 = ">" (arrow), 3 = "-" (tail/tee).
#' If `hide_tail_on_arrow=TRUE`, edges that are pure "->" are rendered as a clean arrow
#' (no tee at the tail); all other PAG combinations are drawn faithfully.
#'
#' @param amat Square integer matrix with codes \{0,1,2,3\}; typically `fit@amat`.
#' @param name DOT graph name.
#' @param hide_tail_on_arrow Logical aesthetic helper (default TRUE).
#' @return DOT string.

pag_amat_to_dot <- function(amat, name = "g", hide_tail_on_arrow = TRUE) {
  stopifnot(is.matrix(amat), nrow(amat) == ncol(amat))
  p <- ncol(amat)
  
  # Coerce/sanitize
  A <- matrix(0L, nrow = nrow(amat), ncol = ncol(amat), dimnames = dimnames(amat))
  A[] <- suppressWarnings(as.integer(amat))
  A[is.na(A)] <- 0L
  A[!(A %in% 0:3)] <- 0L
  
  V <- colnames(A); if (is.null(V)) V <- as.character(seq_len(p))
  
  q <- function(s) {
    s <- gsub("\\\\", "\\\\\\\\", s)
    s <- gsub('"', '\\"', s)
    s
  }
  code_to_mark <- function(k) if (k == 1L) "odot" else if (k == 2L) "normal" else if (k == 3L) "tee" else "none"
  
  lines <- character()
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    cij <- A[i, j]; cji <- A[j, i]
    if (cij == 0L && cji == 0L) next
    
    # Orient toward the unique 'arrow' if present; otherwise tie-break i<j
    if (xor(cij == 2L, cji == 2L)) {
      from <- if (cji == 2L) j else i
      to   <- if (cji == 2L) i else j
    } else {
      from <- i; to <- j
    }
    
    head_mark <- code_to_mark(A[from, to])   # at 'to'
    tail_mark <- code_to_mark(A[to, from])   # at 'from'
    
    if (isTRUE(hide_tail_on_arrow) && head_mark == "normal" && tail_mark == "tee") {
      lines <- c(lines, sprintf(' "%s" -> "%s" [arrowhead=normal]; ', q(V[from]), q(V[to])))
    } else {
      lines <- c(lines, sprintf(' "%s" -> "%s" [dir=both, arrowtail=%s, arrowhead=%s]; ',
                                q(V[from]), q(V[to]), tail_mark, head_mark))
    }
  }
  
  paste0("digraph ", name, " {\n  node [shape=ellipse];\n",
         paste(lines, collapse = "\n"),
         "\n}")
}