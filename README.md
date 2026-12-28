# knnectr

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/flyconnectome/knnectr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/flyconnectome/knnectr/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**knnectr** finds exact nearest neighbours in large sparse tables, such as the
connectivity of every neuron in a connectome, and turns them into dendrograms
and two-dimensional layouts (UMAP). It never holds the distances between all
pairs of neurons in memory, so it can handle whole connectomes on a laptop.

It is an R interface to the [knnect](https://github.com/flyconnectome/knnect)
Rust library by Philipp Schlegel, which also has a Python interface.

> **knnectr is at an early stage.** Functions and arguments may still change
> without notice. It is built on the first release of knnect (0.1.0), which is new
> as well. Please report problems as
> [issues](https://github.com/flyconnectome/knnectr/issues).

## Installation

There are no binary packages yet, so knnectr is compiled when you install it.
This needs [Rust](https://rust-lang.org) 1.88 or later, as well as the usual tools
for building R packages, and an internet connection.

### macOS

1. Install Apple's command line tools, if you don't have them. In the Terminal:

   ``` sh
   xcode-select --install
   ```

2. Install Rust with [rustup](https://rustup.rs). It goes into your home
   directory and does not need `sudo`:

   ``` sh
   curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh
   ```

   If you already have rustup, make sure that Rust is recent enough:

   ``` sh
   rustup update stable
   ```

3. Install knnectr. In R:

   ``` r
   # install.packages("remotes")
   remotes::install_github("flyconnectome/knnectr")
   ```

R finds Rust in `~/.cargo/bin` by itself, so there is no need to change your
`PATH`. On a Mac with Apple silicon, use the arm64 version of R:
`R.version$arch` should be `"aarch64"`.

### Linux

As for macOS, with a C compiler such as `gcc` in place of step 1.

### Windows

Install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) and
[rustup](https://rustup.rs), then choose the version of Rust that works with R:

``` sh
rustup toolchain install 1.100.1 --target x86_64-pc-windows-gnu
rustup default 1.100.1
```

Then install knnectr as in step 3 above. Rust 1.101 and later do not work with
Rtools45, as they [need a newer linker](https://github.com/rust-lang/rust/issues/168217).

## Example

``` r
library(knnectr)

# 1,000 neurons in columns, of 10 types that prefer different partners
set.seed(42)
type <- rep(1:10, each = 100)
strength <- matrix(runif(2000 * 10)^8, nrow = 2000)
x <- Matrix::Matrix(matrix(rpois(2000 * 1000, 3 * strength[, type]), nrow = 2000),
                    sparse = TRUE)

# the 50 nearest neighbours of each neuron by cosine distance
nn <- knn_neighbors(x, n_neighbors = 50)

# a dendrogram, which is an ordinary hclust object
hc <- knn_ward(x, nn)
table(cutree(hc, k = 10), type)

# a layout
xy <- knn_umap(nn)
plot(xy, col = type, asp = 1)
```

| Function | Does |
|---|---|
| `knn_neighbors()` | Exact nearest neighbours. With `groups`, finds neighbours in every group, such as every dataset |
| `knn_ward()` | A dendrogram from the table and its neighbours, using Ward's method |
| `knn_average()` | A dendrogram from neighbours alone, using average linkage |
| `knn_umap()` | A two-dimensional layout |
| `combine_features()` | Combines input and output partners, to compare neurons by both |

Only 2 threads are used by default. Set `options(Ncpus = 8)`, for example, to use
more.

### Good to know

* Neighbours are exact, but dendrograms are approximate, since only neighbours
  are joined. They get closer to those of `hclust()` with more neighbours. Large
  clusters near the top of the tree are the most affected.
* Neighbours have the same format as in [uwot](https://github.com/jlmelville/uwot),
  and `knn_umap()` shares its argument names. To make the layout with uwot, which
  has many more options, use `uwot::umap2(X = NULL, nn_method = nn)`.

### Speed

On an Apple M3 Max, for a table of 165,452 neurons by 11,731 cell types with 12.7
million values:

| Step | Time |
|---|---|
| `knn_neighbors()`, 50 neighbours, 14 threads | 11 s |
| `knn_neighbors()`, 50 neighbours, 2 threads | 39 s |
| `knn_ward()` | 12 s |
| `knn_umap()`, 15 neighbours | 55 s |

Finding neighbours and building the dendrogram took up to 2 GB of memory. The
distances between all pairs would need over 100 GB.

## Acknowledgements

All the hard work is done by [knnect](https://github.com/flyconnectome/knnect). The
interface to Rust uses [extendr](https://extendr.github.io), and the format of
neighbours and layouts follows [uwot](https://github.com/jlmelville/uwot) by James
Melville.
