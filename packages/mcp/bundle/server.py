"""Entry point of the desktop extension: the MCP server over stdio."""

import sys

from meshioplusplus.mcp import main

if __name__ == "__main__":
    sys.exit(main())
