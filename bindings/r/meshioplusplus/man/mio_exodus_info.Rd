\name{mio_exodus_info}
\alias{mio_exodus_info}
\title{Copy an Exodus side channel}
\usage{mio_exodus_info(info)}
\arguments{\item{info}{A format-info handle from \code{mio_read_with_info()} of an Exodus file.}}
\description{Copy what an Exodus file says beside its mesh (information and QA records, assemblies) into plain R values.}
\value{A list with \code{info_records} (a character vector), \code{qa_records}
(a list with one \code{c(name, version, date, time)} per producing code) and
\code{assemblies} (a list of \code{name}, \code{id}, \code{type} and
\code{members}). \code{type} says what the members are, as Exodus codes it: 1
element blocks, 2 node sets, 3 side sets, 16 assemblies; \code{members} holds
their names. \code{mio_write_with_info()} writes all three back from the handle
itself.}
