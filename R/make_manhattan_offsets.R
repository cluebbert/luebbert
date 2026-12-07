#' Make table of offsets for plotting manhattans
#'
#' @param df dataframe of gwas results with chromosome and position columns
#' @param chrom.col character - name of chromosome column
#' @param pos.col character - name of position column
#' @param chrom.size.table dataframe, optional, first column is chromosomes and second is the maximum
#' chromosome size for the reference. this will ensure that even you have subset your gwas results
#' the plotted size of the real chromosomes will be accurate.
#'
#' @return table of offsets to add for each chromosome to get genome in continuous line
#' @export
#'
#' @examples
#' # example
make_manhattan_offsets <- function(df, chrom.col, pos.col, chrom.size.table = NULL){
  df.sub <- df %>%
    ungroup() %>%
    select(one_of(chrom.col, pos.col)) %>%
    setNames(c("chrom.col", "pos.col"))

  if(!is.null(chrom.size.table)){
    # format chrom.size.table
    df.chroms <- unique(df.sub$chrom.col)
    chrom.size.table <- chrom.size.table %>%
      setNames(c("chrom.col", "max.pos")) %>%
      filter(chrom.col %in% df.chroms)

    # check the chrom.size.table has all the chromosomes
    if(!all(unique(df.sub$chrom.col) %in% chrom.size.table$chrom.col)){
      stop("All chromosomes in gwas results not found in chrom.size.table.")
    }
    # set max chrom length as max in df
    offset.table <- df.sub %>%
      left_join(chrom.size.table, by = "chrom.col")
  } else {
    offset.table <- df.sub %>%
      group_by(.data$chrom.col) %>%
      mutate(max.pos = max(.data$pos.col))
  }

  offset.table <- offset.table %>%
    select(-"pos.col") %>%
    distinct() %>%
    arrange(.data$chrom.col) %>%
    ungroup() %>%
    mutate(lag_max = dplyr::lag(.data$max.pos, 1)) %>% # need to account for the fact that chrom 1 does not have offset
    mutate(lag_max = case_when(is.na(.data$lag_max) ~ 0,
                               TRUE ~ as.numeric(.data$lag_max))) %>%
    mutate(offset = cumsum(.data$lag_max)) %>%
    # get chromosome center
    mutate(lag.offset = dplyr::lead(offset)) %>%
    mutate(lag.offset = case_when(is.na(lag.offset) ~ max.pos + offset,
                                  TRUE ~ lag.offset)) %>%
    rowwise() %>%
    mutate(chrom.center = median(c(offset, lag.offset))) %>%
    select(-"max.pos", -"lag_max", -"lag.offset")

  names(offset.table)[1] <- "chromosome"

  return(offset.table)
}
