
#' Hello World Function
#' 
#' A simple function that returns a greeting message.
#' 
#' @param name Character string. Name to greet (default: "World")
#' @return Character string with greeting
#' @examples
#' hello_world()
#' hello_world("R User")
#' @export
hello_world <- function(name = "World") {
    paste("Hello,", name, "!")
}
