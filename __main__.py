from v2ecoli.browser.server import main

# Guarded: v2ecoli's composite registry imports every submodule while it
# discovers generators, and must not start the server by doing so.
if __name__ == "__main__":
    main()
