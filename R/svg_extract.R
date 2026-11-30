#' Extract Coordinates, Sample Names, and Colors from the SVG File
#'
#' @param svg.path The path of an SVG file. 
#' @inheritParams spatial_hm 
#' @inheritParams svg_attr

#' @return A 3-length list, the first component is a data frame of the coordinates, the second is a vector of all sample/path names, and the third is the fill colors.
#' @keywords Internal
#' @noRd

#' @author Jianhai Zhang \email{jzhan067@@ucr.edu} \cr Dr. Thomas Girke \email{thomas.girke@@ucr.edu}

#' @references
#' https://www.gimp.org/tutorials/ 
#' https://inkscape.org/en/doc/tutorials/advanced/tutorial-advanced.en.html 
#' http://www.microugly.com/inkscape-quickguide/
#' Jeroen Ooms (2018). rsvg: Render SVG Images into PDF, PNG, PostScript, or Bitmap Arrays. R package version 1.3. https://CRAN.R-project.org/package=rsvg 
#' Hadley Wickham, Jim Hester and Jeroen Ooms (2019). xml2: Parse XML. R package version 1.2.2. https://CRAN.R-project.org/package=xml2
#' R Core Team (2018). R: A language and environment for statistical computing. R Foundation for Statistical Computing, Vienna, Austria. RL https://www.R-project.org/
#' Wickham H, François R, Henry L, Müller K (2022). _dplyr: A Grammar of Data Manipulation_. R package version 1.0.9, <https://CRAN.R-project.org/package=dplyr> 

#' @importFrom rsvg rsvg_ps 
#' @importFrom xml2 read_xml xml_length xml_children xml_name xml_attr xml_remove xml_text xml_attrs write_xml xml_serialize
#' @importFrom parallel detectCores mclapply

svg_extract <- function(svg.path, feature=NULL, srsc=FALSE) {
  # svg_attr = spatialHeatmap:::svg_attr
  # tit_id = spatialHeatmap:::tit_id

  
  # save(svg.path, feature, srsc, file='svg.df.all')
  # Make sure the style is correct. If the stroke width is not the same across polygons such as '0.0002px', '0.216px', some stroke outlines cannot be recognised by 'PostScriptTrace'. Then some polygons are missing. Since the ggplot is based on 'stroke' not 'fill'.
  options(stringsAsFactors=FALSE)
  id <- NULL
  doc <- read_xml(svg.path); svg.r <- xml_serialize(doc, NULL); spa <- xml_attr(doc, 'space')
  if (!is.na(spa)) if (spa=='preserve') xml_set_attr(doc, 'xml:space', 'default')
  # Even though 'out' and 'ply' are not returned by 'svg_attr', the paths in doc are broken accordingly, since the node in doc are pointed, any change on the node is actually changing the doc. 
  # Paths in 'a' node are recognised in .ps.xml file, so all 'a' nodes in ply and out groups are removed. 
  svg.attr <- svg_attr(doc, feature=feature); if (is(svg.attr, 'character')) return(svg.attr)
  df.attr <- svg.attr[['df.attr']]; df.attr$feature <- make.names(df.attr$feature)
  out <- svg.attr[['out']]; ply <- svg.attr[['ply']]
  chdn.out <- xml_children(out); chdn.ply <- xml_children(ply)
  na.all <- c(xml_name(chdn.out), xml_name(chdn.ply))
  chdn.all <- c(chdn.out, chdn.ply)
  na.no <- na.all[!na.all %in% c('g', 'path', 'rect', 'ellipse', 'use', 'title')]
  if (length(na.no)>0) { cat('\n\n'); cat('Warning: accepted SVG elements are "g", "path", "rect", "ellipse", "use", and "title". Please remove these elements in Inkscape:', na.no, '\n\n') }
  # Obtain the overlay angle.
  ovl.agl <- 0; if (srsc==TRUE) {
    idx.ovl <- df.attr$feature=='overlay'
    if (sum(idx.ovl)!=1) return('When visualizing spatially resolved single-cell data, only one overlay shape is required!')
    ovl.agl <- as.numeric(gsub('(.*\\()(.*)(\\))', '\\2', xml_attr(chdn.all[idx.ovl][[1]], 'transform')))
  }
  # Get ids and titles for every path, including paths inside groups, except for 'a' nodes.
  tit <- id.all <- sub.feature <- NULL
  for (i in seq_along(chdn.all)) {
    if (df.attr$element[i]=='g') {
     na <- xml_name(xml_children(chdn.all[[i]]))
     len <- xml_length(chdn.all[[i]])-sum(na=='title')
     tit0 <- rep(df.attr$feature[i], len)
     # Add the distinct pattern '__\\d+$' to each path in a group for easy recognition downstream.
     if (len>1) tit0 <- paste0(tit0, '__', seq_along(tit0))
     tit <- c(tit, tit0)
     id0 <- rep(df.attr$id[i], len); id.all <- c(id.all, id0)
     sub.feature <- c(sub.feature, tit_id(xml_children(chdn.all[[i]])[na!='title']))
     # If the styles in paths of a group are different with group style, they can lead to messy 'fill' and 'stroke' in '.ps.xml', so they are set NULL. This step is super important.
     # xml_set_attr(xml_children(chdn.all[[i]]), 'style', NULL)

    } else if (df.attr$element[i]=='use') {

      ref <- paste0('#', df.attr$id)
      w <- which(ref %in% xml_attr(chdn.all[[i]], 'href'))
      # If reference is inside a group, since a group contains no nested groups, so the reference is a single path and the use node must has 1 shape.
      if (length(w)==0) {
        tit <- c(tit, df.attr$feature[i]); id.all <- c(id.all, df.attr$id[i])
        sub.feature <- c(sub.feature, df.attr$feature[i]) 
      }
      # If reference is outside a group.
      if (length(w)>0) if (df.attr$element[w]=='g') {
        na <- xml_name(xml_children(chdn.all[[w]]))
        # Length of the reference group (g).
        len.r <- xml_length(chdn.all[[w]])-sum(na %in% c('a', 'title'))
        tit0 <- rep(df.attr$feature[i], len.r)
        tit0 <- paste0(tit0, '__', seq_along(tit0))
        tit <- c(tit, tit0); id0 <- rep(df.attr$id[i], len.r)
        id.all <- c(id.all, id0)
        sub.feature <- c(sub.feature, tit0) 
      } else {
        tit <- c(tit, df.attr$feature[i]); id.all <- c(id.all, df.attr$id[i]) 
        sub.feature <- c(sub.feature, df.attr$feature[i]) 
      }
    } else { 
      tit <- c(tit, df.attr$feature[i]); id.all <- c(id.all, df.attr$id[i]) 
      sub.feature <- c(sub.feature, df.attr$feature[i]) 
    }
  }; tis.path <- gsub("__\\d+$", "", tit)
  # Include subfeatures (features in groups).
  reps <- table(tis.path)[unique(tis.path)]
  df.attr.rep <- df.attr[rep(rownames(df.attr), reps), ]
  df.attr.rep$sub.feature <- sub.feature
  # feature: top-level feature name, derived from its title or, when no title exists, its ID.
  # id: SVG ID of the top-level group or standalone shape.
  # sub.feature: must be unique, label identifying a child shape within a group. For a standalone shape, it equals feature. Sub.feature uses the title when present, otherwise the ID.
  # element: top-level SVG element type, such as g, path, rect, ellipse, or use.
  # parent: ID of the outline or main-shape layer containing the element. 
  # index: one global number per attribute row and coordinate shape (subfeature).
  # index.all: one number per shape of top-level group or standalone shape across both layers (outline and main shape), counting both layers together. All children of a group share the same value.
  # index.sub: one number per shape of top-level group or standalone shape in each layer independently, restarting in the next laer. All children of a group share the same value.
  df.attr.rep$index <- seq_along(sub.feature)
  cna.attr.sel <- c('feature', 'id', 'fill', 'stroke', 'sub.feature', 'index', 'element') 
  df.attr.rep <- df.attr.rep[, c(cna.attr.sel, setdiff(colnames(df.attr.rep), cna.attr.sel))]

  # style <- 'fill:#46e8e8;fill-opacity:1;stroke:#000000;stroke-width:3;stroke-miterlimit:4;stroke-dasharray:none;stroke-opacity:1' # 'fill' is not necessary. In Inkscape, resizing a "group" causes "matrix" in "transform" (relative positions) attribute, and this can lead to related polygons uncolored in the spatial heatmaps. Solution: ungroup and regroup to get rid of transforms and get absolute positions.
  # Change 'style' of all polygons. Since in SVG code, if no fill in style, no fill in ".ps.xml", so is the stroke.
  # "stroke" >= 0.51 px always introduces coordinates in .ps.xml, no matter "fill" is "none" or not. If "stroke" < 0.5 px, even though "fill" is not "none" there is no coordinates in ps.xml. E.g. irregular paths of dots. 
  # xml_set_attr(chdn.out, 'style', style); xml_set_attr(chdn.ply, 'style', style)  
  # xml_set_attr(out, 'style', style); xml_set_attr(ply, 'style', style)  

  # SVG shape coordinates 
  # '_\\d+$' introduces a potential bug, since the original single-path tissues can have '_\\d+$' pattern. Solution: in upstream append '__1', '__2', ... to the paths in a group.
  coord <- svg_coords(doc = doc, attribute = df.attr.rep)  
 
  w.h <- c(max(coord$x) - min(coord$x), max(coord$y) - min(coord$y))
  names(w.h) <- c('width', 'height')
  
  lis <- list(coordinate=coord, attribute=df.attr.rep, dimension = w.h, angle=ovl.agl, svg.obj=svg.r); return(lis)
}

#' Extract children, id, element name from outline and tissue layer

#' @param doc The document of SVG
#' @keywords Internal
#' @noRd

out_ply <- function(doc) {
  len <- xml_length(doc); out <- xml_children(doc)[[len-1]]
  ply <- xml_children(doc)[[len]]
  # If out is not a group, it is assigned an empty node.
  if (xml_name(out)!='g') { xml_add_child(out, 'empty', .where=0); out1 <- xml_children(out)[[1]]; xml_remove(xml_children(out)[[1]], free=FALSE); out <- out1 }
  # If ply is not a group, it is assigned an empty node.
  if (xml_name(ply)!='g') { xml_add_child(ply, 'empty', .where=0); ply1 <- xml_children(ply)[[1]]; xml_remove(xml_children(ply)[[1]], free=FALSE); ply <- ply1 }
  chdn.out <- xml_children(out); chdn.ply <- xml_children(ply)
  id.all <- make.names(c(xml_attr(chdn.out, 'id'), xml_attr(chdn.ply, 'id')))
  na.all <- c(xml_name(chdn.out), xml_name(chdn.ply))
  return(list(out=out, ply=ply, chdn.out=chdn.out, chdn.ply=chdn.ply, id.all=id.all, na.all=na.all))
}

#' If the node is a single path or group, extract the tissue name from title or id
#' @param node A single node or group.
#' @keywords Internal
#' @noRd

tit_id <- function(node) {
  cld0 <- xml_children(node); na0 <- xml_name(cld0)
  idx <- grep('^title$', na0, ignore.case=TRUE)[1]
  if (!is.na(idx)) { tis <- xml_text(cld0[idx]); if (tis=='') tis <- xml_attr(node, 'id') } else tis <- xml_attr(node, 'id')
  return(tis)
}


#' Extract prepared SVG coordinates using upstream attribute labels and indices
#'
#' @param doc prepared SVG document of class \code{xml_document}, as
#'   returned by \code{read_xml()}. The input document is preserved.
#' @param attribute unchanged df.attr.rep; feature supplies labels, index
#'   identifies shapes.
#' @param coord.scale positive multiplier; 10 matches the legacy coordinate
#'   convention.
#'
#' @details
#' A working copy of the input document is created in memory before
#' reference expansion and color tagging. Source checks run before
#' tagging; missing imported paths are allowed. Temporary conversion
#' files are managed internally; no upstream SVG file is required.
#'
#' @return A tibble containing \code{x}, \code{y}, \code{feature}, and
#'   \code{index}; only multi-path features receive local suffixes \code{__1},
#'   \code{__2}, and so on.
#' @keywords Internal
#' @noRd
#'
#' @references
#' Wickham H, Hester J, Ooms J (2026). _xml2: Parse XML_.
#' doi:10.32614/CRAN.package.xml2
#' <https://doi.org/10.32614/CRAN.package.xml2>. R package version 1.5.2,
#' <https://CRAN.R-project.org/package=xml2>.
#'
#' Ooms J (2025). _rsvg: Render SVG Images into PDF, PNG, (Encapsulated)
#' PostScript, or Bitmap Arrays_. doi:10.32614/CRAN.package.rsvg
#' <https://doi.org/10.32614/CRAN.package.rsvg>. R package version 2.7.0,
#' <https://CRAN.R-project.org/package=rsvg>.
#'
#' Potter S, Murrell P (2024). _grImport2: Importing 'SVG' Graphics_.
#' doi:10.32614/CRAN.package.grImport2
#' <https://doi.org/10.32614/CRAN.package.grImport2>. R package version 0.3-3,
#' <https://CRAN.R-project.org/package=grImport2>.
#'
#' R Core Team (2026). _R: A Language and Environment for Statistical
#' Computing_. R Foundation for Statistical Computing, Vienna, Austria.
#' doi:10.32614/R.manuals <https://doi.org/10.32614/R.manuals>.
#' <https://www.R-project.org/>.
#'
#' Müller K, Wickham H (2026). _tibble: Simple Data Frames_.
#' doi:10.32614/CRAN.package.tibble
#' <https://doi.org/10.32614/CRAN.package.tibble>. R package version 3.3.1,
#' <https://CRAN.R-project.org/package=tibble>.
#'
#' Wickham H, François R, Henry L, Müller K, Vaughan D (2026). _dplyr: A
#' Grammar of Data Manipulation_. doi:10.32614/CRAN.package.dplyr
#' <https://doi.org/10.32614/CRAN.package.dplyr>. R package version 1.2.1,
#' <https://CRAN.R-project.org/package=dplyr>.
#'
#' @importFrom dplyr arrange bind_rows
#' @importFrom grDevices col2rgb
#' @importFrom grImport2 readPicture
#' @importFrom methods slot
#' @importFrom rsvg rsvg_svg
#' @importFrom tibble tibble
#' @importFrom xml2 read_xml write_xml xml_name xml_set_attr
#'
#' @examples
#' coord.new <- svg_coords(doc, df.attr.rep)
svg_coords <- function(doc, attribute, coord.scale = 10) {
  # Declare the data-masked column used to order extracted coordinates.
  index <- NULL
  needed <- c("xml2", "rsvg", "grImport2", "dplyr", "tibble")
  available <- vapply(needed, requireNamespace, logical(1), quietly = TRUE)
  if (!all(available)) stop("Missing packages: ",
                            paste(needed[!available], collapse = ", "))
  if (length(coord.scale) != 1L || !is.finite(coord.scale) || coord.scale <= 0) {
    stop("coord.scale must be a positive finite number.")
  }

  if (!inherits(doc, "xml_document") || !identical(xml_name(doc), "svg")) {
    stop(
      "doc must be an xml2 xml_document containing a prepared SVG.",
      call. = FALSE
    )
  }

  # Copy the input before reference expansion or color tagging changes nodes.
  doc.work <- svg_expand_uses(read_xml(as.character(doc)))
  svg_check_expanded(doc.work, attribute)
  nodes <- svg_identity_plan(doc.work, attribute)
  ids <- as.integer(attribute[["index"]])

  # Cairo can discard SVG names and reorder paths. RGB preserves each upstream
  # feature index so decoding restores its identity and attribute-row order.
  # Missing indices identify lost shapes; unexpected indices flag extra/unmapped
  # shapes. Equal path counts alone cannot detect these identity changes.
  colors <- sprintf("#%06X", ids)
  for (i in seq_along(nodes)) {
    xml_set_attr(nodes[[i]], "style", paste0(
      "fill:none;stroke:", colors[[i]],
      ";stroke-width:3;stroke-linecap:butt;stroke-linejoin:miter;",
      "stroke-miterlimit:4;stroke-opacity:1;opacity:1;stroke-dasharray:none"
    ))
  }
  tagged <- tempfile(fileext = ".svg")
  cairo <- tempfile(fileext = ".svg")
  on.exit(unlink(c(tagged, cairo)), add = TRUE)
  write_xml(doc.work, tagged)
  rsvg_svg(tagged, file = cairo)
  pic <- readPicture(cairo, warn = FALSE)

  # Extract coordinates and decoded indices before assigning any feature names.
  paths <- svg_picture_paths(pic)
  pieces <- if (length(paths)) {
    height <- max(slot(slot(pic, "summary"), "yscale"))
    lapply(paths, function(part) {
      xy <- svg_path_xy(part[["object"]])
      color <- part[["color"]]
      rgba <- if (length(color) == 1L && !is.na(color)) {
        tryCatch(col2rgb(color), error = function(e) NULL)
      } else NULL
      index <- if (is.null(rgba)) NA_integer_ else {
        as.integer(rgba[1, 1] * 65536 + rgba[2, 1] * 256 + rgba[3, 1])
      }
      tibble(
        x = coord.scale * xy[["x"]],
        y = coord.scale * (height - xy[["y"]]),
        index = index
      )
    })
  } else list()
  coordinate.all <- if (length(pieces)) {
    bind_rows(pieces) |> arrange(index)
  } else {
    tibble(x = double(), y = double(), index = integer())
  }

  # Retain by decoded index and report omissions/exclusions without stopping.
  svg_keep_overlap(coordinate.all, attribute)
}


#' Resolve local <use> elements in a working copy of an already-prepared SVG
#'
#' @param doc xml2 SVG document; source files and upstream attributes are
#'   unchanged.
#'
#' @return An \code{xml_document} containing the expanded working SVG,
#'   reparsed to give added nodes stable XPath identities.
#' @keywords Internal
#' @noRd
#'
#' @references
#' Wickham H, Hester J, Ooms J (2026). _xml2: Parse XML_.
#' doi:10.32614/CRAN.package.xml2
#' <https://doi.org/10.32614/CRAN.package.xml2>. R package version 1.5.2,
#' <https://CRAN.R-project.org/package=xml2>.
#'
#' @importFrom xml2 read_xml xml_add_child xml_attr xml_find_all xml_find_first
#' @importFrom xml2 xml_name xml_set_attr xml_set_name xml_text
#'
#' @examples
#' doc <- svg_expand_uses(doc)
svg_expand_uses <- function(doc) {
  ref.doc <- read_xml(as.character(doc))
  refs <- xml_find_all(ref.doc, "//*[@id]")
  ref.ids <- xml_attr(refs, "id")
  supported <- c("g", "path", "rect", "ellipse", "circle", "line",
                 "polygon", "polyline", "use")
  expanded <- 0L

  repeat {
    uses <- xml_find_all(doc, "//*[local-name()='use']")
    if (!length(uses)) break
    expanded <- expanded + 1L
    if (expanded > 10000L) stop("Circular or excessive SVG references.")

    node <- uses[[1]]
    href <- xml_text(xml_find_first(
      node, "./@*[local-name()='href']"
    ))
    if (is.na(href) || !startsWith(href, "#")) {
      stop("Only local SVG references are supported.")
    }
    found <- which(ref.ids == substring(href, 2L))
    if (length(found) != 1L) stop("Ambiguous or missing reference: ", href)
    ref <- refs[[found]]
    if (!xml_name(ref) %in% supported) {
      stop("Unsupported reference target: ", xml_name(ref))
    }

    # SVG x/y translation is inside the use element's own transform.
    offset <- vapply(c("x", "y"), function(key) {
      val <- xml_attr(node, key)
      if (is.na(val)) return(0)
      num <- suppressWarnings(as.numeric(sub("px$", "", trimws(val))))
      if (!is.finite(num)) stop("Unsupported <use> offset: ", val)
      num
    }, numeric(1))

    xml_set_name(node, "g")
    xml_set_attr(node, "data-shm-original-element", "use")
    inner <- xml_add_child(node, "g")
    xml_set_attr(inner, "transform", sprintf(
      "translate(%.17g,%.17g)", offset[[1]], offset[[2]]
    ))
    copied <- xml_add_child(inner, ref, .copy = TRUE)

    # Avoid duplicate IDs introduced by copying referenced subtrees.
    with.ids <- xml_find_all(copied, "descendant-or-self::*[@id]")
    xml_set_attr(with.ids, "id", paste0(
      "shm_copy_", expanded, "_", seq_along(with.ids)
    ))
  }

  # Added nodes must have stable XPath identities after serialization.
  read_xml(as.character(doc))
}


#' Select the source layer groups from the SVG root's final elements
#'
#' @param doc original or expanded SVG document/root.
#'
#' @details
#' Prefer the final pair when IDs are LAYER_OUTLINE and LAYER_EFO in either
#' order. Otherwise return the final element if it is a group; stop if no
#' group qualifies.
#'
#' @return An XML node set containing the selected source groups in SVG
#'   document order.
#' @keywords Internal
#' @noRd
#'
#' @references
#' Wickham H, Hester J, Ooms J (2026). _xml2: Parse XML_.
#' doi:10.32614/CRAN.package.xml2
#' <https://doi.org/10.32614/CRAN.package.xml2>. R package version 1.5.2,
#' <https://CRAN.R-project.org/package=xml2>.
#'
#' R Core Team (2026). _R: A Language and Environment for Statistical
#' Computing_. R Foundation for Statistical Computing, Vienna, Austria.
#' doi:10.32614/R.manuals <https://doi.org/10.32614/R.manuals>.
#' <https://www.R-project.org/>.
#'
#' @importFrom utils tail
#' @importFrom xml2 xml_attr xml_children xml_name
#'
#' @examples
#' layers <- svg_source_layers(doc)
svg_source_layers <- function(doc) {
  root.children <- xml_children(doc)
  last.two <- tail(root.children, 2L)
  if (length(last.two) == 2L &&
      identical(unname(xml_name(last.two)), c("g", "g")) &&
      setequal(unname(xml_attr(last.two, "id")),
                c("LAYER_OUTLINE", "LAYER_EFO"))) {
    return(last.two)
  }
  last.one <- tail(root.children, 1L)
  if (length(last.one) == 1L &&
      identical(unname(xml_name(last.one)), "g")) {
    return(last.one)
  }
  stop(
    "Cannot select shape sources: the final SVG root element must be <g>. ",
    "The final two groups are used together only when their IDs are ",
    "LAYER_OUTLINE and LAYER_EFO, in either order.",
    call. = FALSE
  )
}


#' Check expanded SVG counts independently before assigning upstream identities
#'
#' @param doc working SVG after svg_expand_uses(); layers follow
#'   svg_source_layers().
#' @param attribute unchanged df.attr.rep; feature counts rows, index.all
#'   counts top nodes.
#'
#' @details
#' Groups count once at the top level; their individual shapes count as
#' feature rows.
#'
#' @return \code{TRUE}, invisibly, when both expanded counts match the
#'   upstream attributes. Either mismatch raises a critical error before color
#'   tagging.
#' @keywords Internal
#' @noRd
#'
#' @references
#' Wickham H, Hester J, Ooms J (2026). _xml2: Parse XML_.
#' doi:10.32614/CRAN.package.xml2
#' <https://doi.org/10.32614/CRAN.package.xml2>. R package version 1.5.2,
#' <https://CRAN.R-project.org/package=xml2>.
#'
#' Wickham H, François R, Henry L, Müller K, Vaughan D (2026). _dplyr: A
#' Grammar of Data Manipulation_. doi:10.32614/CRAN.package.dplyr
#' <https://doi.org/10.32614/CRAN.package.dplyr>. R package version 1.2.1,
#' <https://CRAN.R-project.org/package=dplyr>.
#'
#' @importFrom dplyr n_distinct
#' @importFrom xml2 xml_children xml_find_all xml_name
#'
#' @examples
#' svg_check_expanded(doc, df.attr.rep)
svg_check_expanded <- function(doc, attribute) {
  required <- c("feature", "index.all")
  if (!all(required %in% names(attribute))) {
    stop("attribute must contain: ", paste(required, collapse = ", "))
  }
  layers <- svg_source_layers(doc)
  tags <- c("path", "rect", "ellipse", "circle", "line",
            "polygon", "polyline")
  top.nodes <- xml_children(layers)
  top.count <- sum(xml_name(top.nodes) %in% c("g", tags))
  expected.top <- n_distinct(attribute[["index.all"]])
  if (top.count != expected.top) {
    stop(
      "Expanded SVG top-level shape count mismatch: found ", top.count,
      " groups/shapes, but attribute describes ", expected.top,
      " top-level entries (index.all). Extraction stopped before color tagging.",
      call. = FALSE
    )
  }

  # Count drawable shapes in the SVG itself, including expanded group children.
  shape.test <- paste(sprintf("local-name()='%s'", tags), collapse = " or ")
  shapes <- xml_find_all(layers, paste0(
    ".//*[", shape.test, "]",
    "[not(ancestor::*[local-name()='defs' or local-name()='clipPath'",
    " or local-name()='mask' or local-name()='pattern'",
    " or local-name()='symbol'])]"
  ))
  expected.count <- length(attribute[["feature"]])
  if (length(shapes) != expected.count) {
    stop(
      "Expanded SVG shape/feature count mismatch: found ", length(shapes),
      " individual shapes, but attribute has ", expected.count,
      " feature rows. Extraction stopped before color tagging.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}


#' Associate each source shape with an existing upstream attribute row
#'
#' @param doc prepared, expanded SVG document.
#' @param attribute unchanged df.attr.rep from svg_extract().
#'
#' @return A list of source nodes ordered exactly as the upstream attribute
#'   rows.
#' @keywords Internal
#' @noRd
#'
#' @references
#' Wickham H, Hester J, Ooms J (2026). _xml2: Parse XML_.
#' doi:10.32614/CRAN.package.xml2
#' <https://doi.org/10.32614/CRAN.package.xml2>. R package version 1.5.2,
#' <https://CRAN.R-project.org/package=xml2>.
#'
#' @importFrom xml2 xml_attr xml_children xml_find_all xml_name xml_parent
#' @importFrom xml2 xml_text
#'
#' @examples
#' nodes <- svg_identity_plan(doc, df.attr.rep)
svg_identity_plan <- function(doc, attribute) {
  required <- c("feature", "id", "sub.feature", "index", "element",
                "parent", "index.all")
  if (!all(required %in% names(attribute))) {
    stop("attribute must contain: ", paste(required, collapse = ", "))
  }
  n <- nrow(attribute)
  if (!n || anyNA(attribute[["feature"]]) ||
      any(!nzchar(as.character(attribute[["feature"]])))) {
    stop("attribute must contain rows with nonmissing, nonempty feature labels.")
  }
  if (!identical(as.integer(attribute[["index"]]), seq_len(n))) {
    stop("Upstream attribute indices must be ordered 1, ..., n.")
  }
  if (n > 16777215L) stop("Too many shapes for unique RGB identity tags.")

  # Match the original out/ply layer ordering, including index.all positions.
  layers <- svg_source_layers(doc)
  top.nodes <- xml_children(layers)
  tags <- c("path", "rect", "ellipse", "circle", "line",
            "polygon", "polyline")
  shape.test <- paste(sprintf("local-name()='%s'", tags), collapse = " or ")
  nodes <- vector("list", n)

  for (top.index in unique(attribute[["index.all"]])) {
    rows <- which(attribute[["index.all"]] == top.index)
    if (length(top.index) != 1L || is.na(top.index) ||
        top.index < 1L || top.index > length(top.nodes)) {
      stop("Invalid upstream index.all.")
    }
    node <- top.nodes[[top.index]]
    node.id <- make.names(xml_attr(node, "id"))
    parent.id <- make.names(xml_attr(xml_parent(node), "id"))
    if (!all(attribute[["id"]][rows] == node.id) ||
        !all(attribute[["parent"]][rows] == parent.id)) {
      stop("Source IDs disagree with upstream attributes at index.all ",
           top.index, ".")
    }
    element <- unique(attribute[["element"]][rows])
    if (length(element) != 1L) stop("Mixed upstream element types.")

    if (element == "use") {
      if (!identical(xml_attr(node, "data-shm-original-element"),
                     "use")) {
        stop("Expected an expanded <use> element: ", node.id)
      }
      children <- xml_find_all(node, paste0(
        ".//*[", shape.test, "]",
        "[not(ancestor::*[local-name()='defs' or local-name()='clipPath'",
        " or local-name()='mask' or local-name()='pattern'])]"
      ))
    } else if (element == "g") {
      children <- xml_children(node)
      children <- children[xml_name(children) != "title"]
      if (!all(xml_name(children) %in% tags)) {
        stop("Unsupported child in source group: ", node.id)
      }
      # The same child-title/ID rule was used to build sub.feature upstream.
      child.labels <- vapply(children, function(child) {
        titles <- xml_children(child)
        titles <- titles[tolower(xml_name(titles)) == "title"]
        label <- if (length(titles)) xml_text(titles[[1]]) else ""
        if (is.na(label) || !nzchar(label)) label <- xml_attr(child, "id")
        label
      }, character(1))
      if (!identical(unname(child.labels),
                     as.character(attribute[["sub.feature"]][rows]))) {
        stop("Source child order differs from upstream sub.feature for ",
             node.id, ".")
      }
    } else if (element %in% tags) {
      children <- list(node)
    } else {
      stop("Unsupported source element: ", element)
    }

    if (length(children) != length(rows)) {
      stop("Source shape count differs from attribute rows for ", node.id,
           ": ", length(children), " versus ", length(rows), ".")
    }
    nodes[rows] <- lapply(seq_along(children), function(j) children[[j]])
  }
  if (any(vapply(nodes, is.null, logical(1)))) stop("Incomplete shape plan.")
  nodes
}


#' Collect imported paths and their stroke colors, including inherited colors
#'
#' @param obj grImport2 Picture or one of its child objects.
#' @param inherited parent stroke color, if any.
#'
#' @return A list with one entry per imported path. Each entry contains
#'   \code{object}, the path object, and \code{color}, its stroke color.
#' @keywords Internal
#' @noRd
#'
#' @references
#' R Core Team (2026). _R: A Language and Environment for Statistical
#' Computing_. R Foundation for Statistical Computing, Vienna, Austria.
#' doi:10.32614/R.manuals <https://doi.org/10.32614/R.manuals>.
#' <https://www.R-project.org/>.
#'
#' Potter S, Murrell P (2024). _grImport2: Importing 'SVG' Graphics_.
#' doi:10.32614/CRAN.package.grImport2
#' <https://doi.org/10.32614/CRAN.package.grImport2>. R package version 0.3-3,
#' <https://CRAN.R-project.org/package=grImport2>.
#'
#' @importFrom methods slot
#'
#' @examples
#' paths <- svg_picture_paths(pic)
svg_picture_paths <- function(obj, inherited = NULL) {
  # Package-qualified class identity avoids grImport's identically named class.
  obj.class <- class(obj)
  kind <- obj.class[[1L]]
  if (!identical(attr(obj.class, "package"), "grImport2")) {
    stop("Expected a grImport2 picture object.")
  }
  if (!kind %in% c("Picture", "PictureGroup", "PicturePath")) {
    stop("Unsupported imported object: ", kind)
  }
  col <- inherited
  if (kind != "Picture") {
    local.col <- slot(obj, "gp")[["col"]]
    if (!is.null(local.col)) col <- local.col
  }
  if (kind == "PicturePath") {
    return(list(list(object = obj, color = col)))
  }
  # Concatenate one level, preserving path records and empty list results.
  as.list(do.call(c, lapply(
    slot(obj, "content"), svg_picture_paths, inherited = col
  )))
}


#' Extract the sampled coordinates of an imported path
#'
#' @param obj grImport2 PicturePath; curves have already been sampled on
#'   import.
#'
#' @return A named list containing numeric \code{x} and \code{y} vectors.
#'   Invalid, empty, nonfinite, or unequal-length coordinates raise an error.
#' @keywords Internal
#' @noRd
#'
#' @references
#' R Core Team (2026). _R: A Language and Environment for Statistical
#' Computing_. R Foundation for Statistical Computing, Vienna, Austria.
#' doi:10.32614/R.manuals <https://doi.org/10.32614/R.manuals>.
#' <https://www.R-project.org/>.
#'
#' Potter S, Murrell P (2024). _grImport2: Importing 'SVG' Graphics_.
#' doi:10.32614/CRAN.package.grImport2
#' <https://doi.org/10.32614/CRAN.package.grImport2>. R package version 0.3-3,
#' <https://CRAN.R-project.org/package=grImport2>.
#'
#' @importFrom methods slot
#'
#' @examples
#' xy <- svg_path_xy(path)
svg_path_xy <- function(obj) {
  segments <- slot(slot(obj, "d"), "segments")
  xx <- unlist(lapply(segments, function(seg) slot(seg, "x")),
               use.names = FALSE)
  yy <- unlist(lapply(segments, function(seg) slot(seg, "y")),
               use.names = FALSE)
  if (!length(xx) || length(xx) != length(yy) ||
      any(!is.finite(xx)) || any(!is.finite(yy))) {
    stop("Invalid imported path coordinates.")
  }
  list(x = xx, y = yy)
}


#' Keep coordinates whose decoded indices occur in the upstream attributes
#'
#' @param coordinate extracted x/y/index table; any existing feature labels
#'   are ignored.
#' @param attribute unchanged df.attr.rep; feature supplies names and index
#'   supplies keys.
#'
#' @details
#' Single-path features keep their name; multi-path features get __1, __2, ...
#' Reports missing indices with feature names, and unrecognized indices only.
#'
#' @return A tibble containing \code{x}, \code{y}, \code{feature}, and
#'   \code{index}. Extraction discrepancies use \code{message()}, not
#'   \code{stop()}.
#' @keywords Internal
#' @noRd
#'
#' @references
#' Müller K, Wickham H (2026). _tibble: Simple Data Frames_.
#' doi:10.32614/CRAN.package.tibble
#' <https://doi.org/10.32614/CRAN.package.tibble>. R package version 3.3.1,
#' <https://CRAN.R-project.org/package=tibble>.
#'
#' Wickham H, François R, Henry L, Müller K, Vaughan D (2026). _dplyr: A
#' Grammar of Data Manipulation_. doi:10.32614/CRAN.package.dplyr
#' <https://doi.org/10.32614/CRAN.package.dplyr>. R package version 1.2.1,
#' <https://CRAN.R-project.org/package=dplyr>.
#'
#' @importFrom dplyr all_of group_by inner_join mutate n n_distinct row_number
#' @importFrom dplyr select ungroup
#' @importFrom tibble tibble
#'
#' @examples
#' coord.keep <- svg_keep_overlap(coord.all, df.attr.rep)
svg_keep_overlap <- function(coordinate, attribute) {
  # Declare data-masked column names locally for package usage checks.
  feature.base <- index <- NULL
  ids <- as.integer(attribute[["index"]])
  feature.names <- as.character(attribute[["feature"]])
  # Count upstream paths before filtering so missing paths keep stable labels.
  # Suffixes are local to each feature; decoded index remains the global key.
  feature.key <- tibble(
    index = ids, feature.base = feature.names
  ) |>
    group_by(feature.base) |>
    mutate(
      feature = if (n() > 1L) {
        paste0(feature.base, "__",
               row_number(index))
      } else feature.base
    ) |>
    ungroup() |>
    select(all_of(c("index", "feature")))

  # Decoded identity determines the label, irrespective of imported-path order.
  coord.keep <- coordinate |>
    select(all_of(c("x", "y", "index"))) |>
    inner_join(feature.key, by = "index") |>
    select(all_of(c("x", "y", "feature", "index")))

  # Report omissions and exclusions during overlap filtering without stopping.
  observed.index <- unique(coordinate[["index"]])
  # Keep missing indices and names aligned by their upstream row positions.
  missing.pos <- which(!(ids %in% observed.index))
  missing.index <- ids[missing.pos]
  extra.index <- setdiff(observed.index, ids)
  issues <- character()
  if (length(missing.index)) {
    issues <- c(issues, paste0(
      "Missing upstream shapes (index: feature): ",
      paste(paste0(
        missing.index, ": ", feature.names[missing.pos]
      ), collapse = ", ")
    ))
  }
  if (length(extra.index)) {
    extra.text <- ifelse(
      is.na(extra.index), "NA (undecodable)", as.character(extra.index)
    )
    issues <- c(issues, paste0(
      "Unrecognized extracted indices excluded: ",
      paste(extra.text, collapse = ", ")
    ))
  }
  if (length(issues)) {
    message(
      "SVG overlap: retained ", n_distinct(coord.keep[["index"]]),
      " of ", length(ids), " upstream shapes; dropped ",
      nrow(coordinate) - nrow(coord.keep), " coordinate rows.\n",
      paste(issues, collapse = "\n")
    )
  }
  coord.keep
}



