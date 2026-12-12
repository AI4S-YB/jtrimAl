/* SPDX-License-Identifier: GPL-3.0-or-later */
package trimal;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import trimal.util.CppOut;

class CliPathEncodingTest {
  @TempDir Path directory;

  private static final String ALIGNMENT = ">first\nAC-GT\n>second\nACAGT\n";
  private final ByteArrayOutputStream stdout = new ByteArrayOutputStream();
  private final ByteArrayOutputStream stderr = new ByteArrayOutputStream();

  private int run(String... args) throws IOException {
    stdout.reset();
    stderr.reset();
    CppOut.redirectStandard(stdout, stderr);
    try {
      if (args[0].equals("readal"))
        return ReadAl.run(args);
      if (args[0].equals("statal"))
        return StatAl.run(args);
      return TrimAl.run(args);
    } finally {
      CppOut.restoreStandard();
    }
  }

  private Path fasta(String name) throws IOException {
    return Files.writeString(directory.resolve(name), ALIGNMENT);
  }

  @Test
  void readalReportsFilenameInUtf8() throws IOException {
    Path input = fasta("caf\u00e9-\u6f22\u5b57.fa");
    assertEquals(0, run("readal", "-in", input.toString(), "-format"));
    assertArrayEquals(("## Input filename\t'" + input + "'\n## Input file format\tfasta\n"
        + "## Input file aligned\tYES\n").getBytes(StandardCharsets.UTF_8), stdout.toByteArray());
    assertEquals(0, stderr.size());
  }

  @Test
  void cliErrorsReportUtf8Paths() throws IOException {
    String missing = directory.resolve("perdu-\u00e9-\u6f22.fa").toString();
    for (String tool : new String[] {"readal", "statal", "trimal"}) {
      assertEquals(-1, run(tool, "-in", missing));
      assertTrue(stderr.toString(StandardCharsets.UTF_8).contains("\"" + missing + "\""));
    }
  }

  @Test
  void generatedMegaTitleUsesUtf8() throws IOException {
    Path input = fasta("caf\u00e9.fa");
    Path output = directory.resolve("sortie-\u6f22.meg");
    assertEquals(0, run("readal", "-in", input.toString(), "-mega", "-out", output.toString()));
    byte[] title = ("#MEGA\n!Title " + input + ";\n").getBytes(StandardCharsets.UTF_8);
    assertArrayEquals(title, Arrays.copyOf(Files.readAllBytes(output), title.length));
    assertEquals(0, stderr.size());
  }

  @Test
  void rawAlignmentBytesAreNotReencoded() throws IOException {
    byte[] input = ALIGNMENT.replace("first", "caf\u00e9").getBytes(StandardCharsets.ISO_8859_1);
    Path path = Files.write(directory.resolve("raw-\u00e9.fa"), input);
    assertEquals(0, run("readal", "-in", path.toString(), "-fasta"));
    assertArrayEquals(input, stdout.toByteArray());
  }

  @Test
  void utf8PathsWorkInAComparisonList() throws IOException {
    Path first = fasta("caf\u00e9.fa"), second = fasta("\u6f22\u5b57.fa");
    Path list = Files.writeString(directory.resolve("compare.txt"), first + "\n" + second + "\n");
    assertEquals(0, run("statal", "-compareset", list.toString(), "-sfc"));
    assertTrue(stdout.toString(StandardCharsets.UTF_8).contains(first.toString()));
    assertTrue(stdout.toString(StandardCharsets.UTF_8).contains(second.toString()));
    assertEquals(0, stderr.size());
    assertEquals(0, run("trimal", "-compareset", list.toString(), "-fasta"));
    assertArrayEquals(ALIGNMENT.getBytes(StandardCharsets.US_ASCII), stdout.toByteArray());
    assertEquals(0, stderr.size());
  }
}
