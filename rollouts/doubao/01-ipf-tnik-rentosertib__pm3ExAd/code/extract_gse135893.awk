BEGIN {
    count = split(rows, row_list, ",")
    for (row_index = 1; row_index <= count; row_index++) keep[row_list[row_index]] = 1
    OFS = "\t"
}
NR > 2 && ($1 in keep) {
    print $1, $2, $3
}
