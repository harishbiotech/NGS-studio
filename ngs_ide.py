"""NGS IDE - version 0.3  (form-based, no scripting)
Left: file tree | Top: workflow forms (tabs) | Bottom: Output / Errors / FastQC
New in 0.3: full FastQC HTML report inside the app + "Expand" to a big window.
Run inside Ubuntu (WSL2):  python ngs_ide.py
"""
import glob
import os
import re
import shlex
import subprocess
import sys
import zipfile

# Chromium (inside QtWebEngine) often cannot use the GPU under WSL; avoid that
os.environ.setdefault("QTWEBENGINE_CHROMIUM_FLAGS", "--disable-gpu")

from PySide6.QtCore import QDir, QProcess, Qt, QUrl
from PySide6.QtGui import QBrush, QColor, QFont
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QComboBox, QFileDialog, QFileSystemModel,
    QFormLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit, QMainWindow,
    QPlainTextEdit, QPushButton, QSpinBox, QSplitter, QTabWidget,
    QTableWidget, QTableWidgetItem, QTreeView, QVBoxLayout, QWidget,
)

try:
    from PySide6.QtWebEngineWidgets import QWebEngineView
    HAVE_WEB = True
except ImportError:      # the app still works; reports open in the browser instead
    HAVE_WEB = False

CONDA_ENV = "ngs"
ERROR_WORDS = ("error", "fatal", "fail", "no such file", "not found",
               "cannot", "exception", "abort", "killed")


def q(path):
    """Quote a path so spaces/special characters are safe in the shell."""
    return shlex.quote(path)


# --------------------------------------------------------------------------
# Pipeline builders: turn the form values into a list of (title, command)
# --------------------------------------------------------------------------
def prepare_reads(steps, v):
    """Common first steps: make folders, FastQC, optional fastp trimming."""
    out, n, s = v["out"], v["threads"], v["sample"]
    r1, r2 = v["r1"], v["r2"]
    raw = " ".join(q(r) for r in (r1, r2) if r)
    steps.append(("Create folders", f"mkdir -p {q(out + '/fastqc')}"))
    steps.append(("FastQC on raw reads", f"fastqc -t {n} --outdir {q(out + '/fastqc')} {raw}"))
    if v["trim"]:
        t1 = f"{out}/{s}_trimmed_R1.fastq.gz"
        t2 = f"{out}/{s}_trimmed_R2.fastq.gz" if r2 else ""
        js, html = f"{out}/{s}_fastp.json", f"{out}/{s}_fastp.html"
        cmd = f"fastp -i {q(r1)} -o {q(t1)} -w {n} -j {q(js)} -h {q(html)}"
        if r2:
            cmd += f" -I {q(r2)} -O {q(t2)}"
        steps.append(("Trim reads with fastp", cmd))
        r1, r2 = t1, t2
    return r1, r2


def build_variant_calling(v):
    steps = []
    r1, r2 = prepare_reads(steps, v)
    out, n, s, ref = v["out"], v["threads"], v["sample"], v["ref"]
    bam, vcf = f"{out}/{s}.sorted.bam", f"{out}/{s}.vcf"
    rg = f"@RG\\tID:{s}\\tSM:{s}\\tPL:ILLUMINA"
    reads = f"{q(r1)} {q(r2)}" if r2 else q(r1)
    steps += [
        ("Index reference (BWA)", f"[ -f {q(ref + '.bwt')} ] || bwa index {q(ref)}"),
        ("Align with BWA-MEM", f"bwa mem -t {n} -R {q(rg)} {q(ref)} {reads} | samtools sort -@ {n} -o {q(bam)} -"),
        ("Index BAM", f"samtools index {q(bam)}"),
        ("Alignment statistics", f"samtools flagstat {q(bam)}"),
        ("Index reference (samtools)", f"samtools faidx {q(ref)}"),
        ("Call variants with bcftools",
         f"bcftools mpileup -Ou -f {q(ref)} {q(bam)} | bcftools call -mv -Ov -o {q(vcf)}"),
        ("Count variants", f"grep -vc '^#' {q(vcf)} || true"),
    ]
    return steps


def build_bulk_rna(v):
    steps = []
    r1, r2 = prepare_reads(steps, v)
    out, n, s, ref = v["out"], v["threads"], v["sample"], v["ref"]
    if v["choices"]["Method"].startswith("Salmon"):
        idx = f"{out}/salmon_index"
        reads = f"-1 {q(r1)} -2 {q(r2)}" if r2 else f"-r {q(r1)}"
        steps += [
            ("Build Salmon index", f"[ -d {q(idx)} ] || salmon index -t {q(ref)} -i {q(idx)} -p {n}"),
            ("Quantify with Salmon", f"salmon quant -i {q(idx)} -l A {reads} -p {n} -o {q(out + '/' + s + '_salmon')}"),
        ]
    else:
        idx, bam = f"{out}/hisat2_index/genome", f"{out}/{s}.sorted.bam"
        reads = f"-1 {q(r1)} -2 {q(r2)}" if r2 else f"-U {q(r1)}"
        summary = f"{out}/{s}_hisat2_summary.txt"
        steps += [
            ("Build HISAT2 index",
             f"mkdir -p {q(out + '/hisat2_index')}; [ -f {q(idx + '.1.ht2')} ] || hisat2-build -p {n} {q(ref)} {q(idx)}"),
            ("Align with HISAT2",
             f"hisat2 -p {n} -x {q(idx)} {reads} --summary-file {q(summary)} | samtools sort -@ {n} -o {q(bam)} -"),
            ("Index BAM", f"samtools index {q(bam)}"),
            ("Alignment statistics", f"samtools flagstat {q(bam)}"),
        ]
    return steps


# --------------------------------------------------------------------------
# Small reusable widgets
# --------------------------------------------------------------------------
class FileField(QWidget):
    """A text box + Browse button. mode: 'file', 'files' or 'dir'."""

    def __init__(self, mode="file"):
        super().__init__()
        self.mode = mode
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.edit = QLineEdit()
        btn = QPushButton("Browse...")
        btn.clicked.connect(self.browse)
        lay.addWidget(self.edit)
        lay.addWidget(btn)

    def browse(self):
        start = self.edit.text().split(";")[0] or QDir.homePath()
        if self.mode == "dir":
            p = QFileDialog.getExistingDirectory(self, "Choose folder", start)
        elif self.mode == "files":
            ps, _ = QFileDialog.getOpenFileNames(self, "Choose files", start)
            p = ";".join(ps)
        else:
            p, _ = QFileDialog.getOpenFileName(self, "Choose file", start)
        if p:
            self.edit.setText(p)

    def paths(self):
        return [p.strip() for p in self.edit.text().split(";") if p.strip()]

    def value(self):
        ps = self.paths()
        return ps[0] if ps else ""


class ReportWindow(QWidget):
    """A big separate window showing one HTML report (FastQC etc.)."""

    def __init__(self, html_path):
        super().__init__()
        self.setWindowTitle(os.path.basename(html_path))
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        close = QPushButton("Close this window (Esc)")
        close.clicked.connect(self.close)
        view = QWebEngineView()
        view.load(QUrl.fromLocalFile(html_path))
        lay.addWidget(close)
        lay.addWidget(view)

    def keyPressEvent(self, event):
        if event.key() == Qt.Key_Escape:
            self.close()
        else:
            super().keyPressEvent(event)


class WorkflowTab(QWidget):
    """One form for a whole workflow (variant calling, bulk RNA-seq...)."""

    def __init__(self, ide, builder, choices, ref_label):
        super().__init__()
        self.ide, self.builder, self.ref_label = ide, builder, ref_label
        form = QFormLayout(self)

        self.r1, self.r2 = FileField(), FileField()
        self.ref, self.out = FileField(), FileField("dir")
        self.sample = QLineEdit("sample1")
        self.threads = QSpinBox()
        self.threads.setRange(1, 12)
        self.threads.setValue(4)
        self.trim = QCheckBox("Trim adapters / low-quality bases (fastp)")
        self.trim.setChecked(True)

        form.addRow("Reads - file 1 (FASTQ):", self.r1)
        form.addRow("Reads - file 2 (optional, paired-end):", self.r2)

        self.combos = {}
        for label, options in choices.items():
            box = QComboBox()
            box.addItems(options)
            box.currentTextChanged.connect(self.update_labels)
            self.combos[label] = box
            form.addRow(label + ":", box)

        self.ref_row = QLabel()
        form.addRow(self.ref_row, self.ref)
        form.addRow("Output folder:", self.out)
        form.addRow("Sample name:", self.sample)
        form.addRow("CPU threads:", self.threads)
        form.addRow("", self.trim)
        run = QPushButton("Run pipeline")
        run.clicked.connect(self.on_run)
        form.addRow("", run)
        self.update_labels()

    def choices(self):
        return {k: c.currentText() for k, c in self.combos.items()}

    def update_labels(self):
        self.ref_row.setText(self.ref_label(self.choices()))

    def on_run(self):
        v = dict(r1=self.r1.value(), r2=self.r2.value(), ref=self.ref.value(),
                 out=self.out.value(), threads=self.threads.value(),
                 trim=self.trim.isChecked(), choices=self.choices(),
                 sample=re.sub(r"[^A-Za-z0-9_-]", "_", self.sample.text().strip() or "sample1"))
        problems = []
        for key, name, required in (("r1", "Reads file 1", True), ("r2", "Reads file 2", False),
                                    ("ref", "Reference", True)):
            if required and not v[key]:
                problems.append(f"{name} is not selected")
            elif v[key] and not os.path.isfile(v[key]):
                problems.append(f"{name} not found: {v[key]}")
        if not v["out"]:
            problems.append("Output folder is not selected")
        if problems:
            self.ide.show_error("Please fix before running:\n- " + "\n- ".join(problems))
            return
        self.ide.start(self.builder(v), v["out"])


class QcTab(QWidget):
    """Just FastQC on any number of FASTQ files."""

    def __init__(self, ide):
        super().__init__()
        self.ide = ide
        form = QFormLayout(self)
        self.files, self.out = FileField("files"), FileField("dir")
        self.threads = QSpinBox()
        self.threads.setRange(1, 12)
        self.threads.setValue(4)
        form.addRow("FASTQ files (select one or many):", self.files)
        form.addRow("Output folder:", self.out)
        form.addRow("CPU threads:", self.threads)
        run = QPushButton("Run FastQC")
        run.clicked.connect(self.on_run)
        form.addRow("", run)

    def on_run(self):
        files, out = self.files.paths(), self.out.value()
        if not files or not out:
            self.ide.show_error("Please choose at least one FASTQ file and an output folder.")
            return
        steps = [("Create folders", f"mkdir -p {q(out + '/fastqc')}"),
                 ("FastQC", f"fastqc -t {self.threads.value()} --outdir {q(out + '/fastqc')} "
                            + " ".join(q(f) for f in files))]
        self.ide.start(steps, out)


# --------------------------------------------------------------------------
# Main window
# --------------------------------------------------------------------------
class NgsIde(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("NGS IDE")
        self.resize(1300, 800)
        mono = QFont("Monospace", 10)
        self.fastqc_dir = None
        self.big_window = None
        self.log_lines, self.current_step = [], ""

        # LEFT: file explorer
        self.model = QFileSystemModel()
        self.model.setRootPath(QDir.homePath())
        self.tree = QTreeView()
        self.tree.setModel(self.model)
        self.tree.setRootIndex(self.model.index(QDir.homePath()))
        for col in (1, 2, 3):
            self.tree.hideColumn(col)

        # TOP RIGHT (2/3): workflow forms
        self.workflows = QTabWidget()
        self.workflows.addTab(QcTab(self), "Quality Control")
        self.workflows.addTab(WorkflowTab(
            self, build_variant_calling,
            {"Aligner": ["BWA-MEM"], "Variant caller": ["bcftools"]},
            lambda c: "Reference genome (FASTA):"), "Variant Calling")
        self.workflows.addTab(WorkflowTab(
            self, build_bulk_rna, {"Method": ["Salmon (low memory)", "HISAT2 + samtools"]},
            lambda c: "Transcriptome (FASTA):" if c["Method"].startswith("Salmon")
            else "Reference genome (FASTA):"), "Bulk RNA-seq")
        soon = QLabel("Single-cell RNA-seq (Scanpy) - coming in a later version.")
        soon.setAlignment(Qt.AlignCenter)
        self.workflows.addTab(soon, "Single-cell RNA-seq")

        # BOTTOM RIGHT (1/3): results tabs
        self.output = QPlainTextEdit(readOnly=True)
        self.errors = QPlainTextEdit(readOnly=True)
        self.output.setFont(mono)
        self.errors.setFont(mono)

        # FastQC page = report chooser + [Summary table | Full report]
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Status", "FastQC module", "File"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)

        self.fastqc_tabs = QTabWidget()
        self.fastqc_tabs.addTab(self.table, "Summary")
        if HAVE_WEB:
            self.web = QWebEngineView()
            self.fastqc_tabs.addTab(self.web, "Full report")

        self.report_box = QComboBox()
        self.report_box.currentIndexChanged.connect(self.show_report)
        expand_btn = QPushButton("Expand to big window")
        expand_btn.clicked.connect(self.expand_report)
        browser_btn = QPushButton("Open in browser")
        browser_btn.clicked.connect(self.open_in_browser)

        top = QHBoxLayout()
        top.addWidget(QLabel("Report:"))
        top.addWidget(self.report_box, 1)
        top.addWidget(expand_btn)
        top.addWidget(browser_btn)
        self.fastqc_page = QWidget()
        box = QVBoxLayout(self.fastqc_page)
        box.addLayout(top)
        box.addWidget(self.fastqc_tabs)

        self.tabs = QTabWidget()
        self.tabs.addTab(self.output, "Output")
        self.tabs.addTab(self.errors, "Errors")
        self.tabs.addTab(self.fastqc_page, "FastQC")

        right = QSplitter(Qt.Vertical)
        right.addWidget(self.workflows)
        right.addWidget(self.tabs)
        right.setSizes([520, 260])
        main = QSplitter(Qt.Horizontal)
        main.addWidget(self.tree)
        main.addWidget(right)
        main.setSizes([260, 1040])
        self.setCentralWidget(main)

        # Background process (window never freezes); stdout+stderr merged
        self.proc = QProcess(self)
        self.proc.setProcessChannelMode(QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self.on_output)
        self.proc.finished.connect(self.on_finished)

    # ---- running ----
    def show_error(self, text):
        self.errors.clear()
        self.errors.appendPlainText(text)
        self.tabs.setCurrentWidget(self.errors)

    def start(self, steps, out_dir):
        if self.proc.state() != QProcess.NotRunning:
            self.show_error("A pipeline is already running. Please wait for it to finish.")
            return
        self.fastqc_dir = os.path.join(out_dir, "fastqc")
        self.log_lines, self.current_step = [], ""
        self.output.clear()
        self.errors.clear()
        self.output.appendPlainText("Commands that will run:")
        for title, cmd in steps:
            self.output.appendPlainText(f"  [{title}]\n  $ {cmd}")
        self.output.appendPlainText("\n----- running -----")
        conda = os.path.expanduser("~/miniconda3/etc/profile.d/conda.sh")
        body = "\n".join(f'echo "=== Step: {t} ==="\n{c}' for t, c in steps)
        script = f"source {conda}; conda activate {CONDA_ENV}\nset -eo pipefail\n{body}"
        self.tabs.setCurrentWidget(self.output)
        self.proc.start("bash", ["-c", script])

    def on_output(self):
        text = bytes(self.proc.readAllStandardOutput()).decode(errors="replace")
        for line in text.replace("\r", "\n").splitlines():
            if not line.strip():
                continue
            self.log_lines.append(line)
            if line.startswith("=== Step:"):
                self.current_step = line.strip("= ").replace("Step: ", "")
            self.output.appendPlainText(line)

    def on_finished(self, code, _status):
        if code == 0:
            self.output.appendPlainText("\nPipeline finished successfully.")
            if self.fastqc_dir and glob.glob(os.path.join(self.fastqc_dir, "*_fastqc.zip")):
                self.load_fastqc()
                self.tabs.setCurrentWidget(self.fastqc_page)
                if HAVE_WEB and self.report_box.count():
                    self.fastqc_tabs.setCurrentIndex(1)   # show the full report
            return
        hits = [l for l in self.log_lines if any(w in l.lower() for w in ERROR_WORDS)]
        msg = [f"FAILED at step: {self.current_step or 'start'}  (exit code {code})", ""]
        msg += hits[-15:] or (["(no error keyword found - see last lines below)"] + self.log_lines[-10:])
        self.show_error("\n".join(msg))

    # ---- FastQC results ----
    def load_fastqc(self):
        # 1) summary table (PASS / WARN / FAIL) from each report's zip
        rows = []
        for z in sorted(glob.glob(os.path.join(self.fastqc_dir, "*_fastqc.zip"))):
            with zipfile.ZipFile(z) as zf:
                name = next((n for n in zf.namelist() if n.endswith("summary.txt")), None)
                if name:
                    for line in zf.read(name).decode().splitlines():
                        parts = line.split("\t")
                        if len(parts) == 3:
                            rows.append(parts)
        colors = {"PASS": "#2e7d32", "WARN": "#ef6c00", "FAIL": "#c62828"}
        self.table.setRowCount(len(rows))
        for i, row in enumerate(rows):
            for j, text in enumerate(row):
                item = QTableWidgetItem(text)
                if j == 0:
                    item.setBackground(QBrush(QColor(colors.get(text, "#555"))))
                    item.setForeground(QBrush(QColor("white")))
                self.table.setItem(i, j, item)

        # 2) list of full HTML reports for the chooser
        self.report_box.clear()
        for html in sorted(glob.glob(os.path.join(self.fastqc_dir, "*_fastqc.html"))):
            self.report_box.addItem(os.path.basename(html), html)

    def show_report(self):
        path = self.report_box.currentData()
        if HAVE_WEB and path:
            self.web.load(QUrl.fromLocalFile(path))

    def expand_report(self):
        path = self.report_box.currentData()
        if not path:
            self.show_error("No FastQC report to show yet. Run FastQC first.")
        elif HAVE_WEB:
            self.big_window = ReportWindow(path)   # keep a reference alive
            self.big_window.showMaximized()
        else:
            self.open_in_browser()

    def open_in_browser(self):
        path = self.report_box.currentData()
        if not path:
            self.show_error("No FastQC report to show yet. Run FastQC first.")
            return
        try:
            win = subprocess.check_output(["wslpath", "-w", path], text=True).strip()
            subprocess.Popen(["explorer.exe", win])
        except Exception as e:
            self.show_error(f"Could not open {path}: {e}")


if __name__ == "__main__":
    app = QApplication(sys.argv)
    win = NgsIde()
    win.show()
    sys.exit(app.exec())
