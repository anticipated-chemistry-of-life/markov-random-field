# Writes the commit of SOURCE_DIR to the header OUTPUT. A tree with uncommitted changes to tracked
# files gets the suffix '-dirty'. file(CONFIGURE) leaves an unchanged header untouched.
execute_process(
  COMMAND git describe --always --dirty --abbrev=12 --exclude=*
  WORKING_DIRECTORY "${SOURCE_DIR}"
  OUTPUT_VARIABLE ACOL_COMMIT
  OUTPUT_STRIP_TRAILING_WHITESPACE
  RESULT_VARIABLE status
  ERROR_QUIET)
if(NOT status EQUAL 0)
  set(ACOL_COMMIT "unknown")
endif()
file(
  CONFIGURE
  OUTPUT "${OUTPUT}"
  CONTENT "#pragma once\n\ninline constexpr const char *ACOL_COMMIT = \"@ACOL_COMMIT@\";\n"
  @ONLY)
