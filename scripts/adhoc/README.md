# Tests and their builds

Each directory holds the tests of one issue, and most of them the build that they were first run with.

The `*_overlay_build.sh` scripts are kept as a record. They put a few new classes on the MAK.jar of 2022, which
was in this repository up to the change for issue 7. Give them that jar and no later one: those of issues 54, 77,
98 and 99 refuse a jar that has these classes, the others do not notice. To get it, in a clone that is not shallow:

```
git show ad627b8544aabc845a4f6770cd0ca3365a62ac05:MAK_build/MAK.jar > MAK-2022.jar
```

Its SHA-256 is `429bd1cfc8d6c608791014848f37046dab8e7d2a030f93e1439ba6e6d0d55a88`. The tests of issue 140 take the
same file as their `SHIPPED_JAR`.

New tests need no overlay: `MAK_build/build.sh` builds the whole jar from the sources, and every
`*_run_tests.sh` takes that jar.
