"""
LSD2Method - LSD2 定年适配器

支持两种后端（``LSD2Config.backend``）：
- ``lsd2``：原版独立 lsd2 二进制（如 v2.4.4，``lsd2 -i tree -d date -s L -o prefix``）。
  输入为独立 lsd2 的 date 文件（首行行数、``tip date``、``mrca(t1,t2) value``），
  年龄轴写成负值（负 Ma，tips=0）；输出解析 ``<prefix>.date.nexus`` 的
  ``[&date=...]`` 注解。``auto``（默认）优先选用独立版，找不到时回退 IQ-TREE2。
- ``iqtree``：基于 IQ-TREE2 ``--date`` 的集成实现（历史通路）。

IQ-TREE 通路的约定：
- 使用 -te 参数而非 -t
- 解析 .timetree.nex 获取节点日期
- 约束语义一律经 models/constraints.to_software_format("lsd2") 集中渲染：
  点校准写 ``-T``、硬区间写 ``-老界:-新界``、单边校准写 ``-T:NA``（上界，
  年龄 ≤ T）/ ``NA:-T``（下界，年龄 ≥ T）。该单边语义经 IQ-TREE 2.3.6 /
  3.1.3 实测回读校准节点年龄确认（``-T:NA`` 解码为 age ≤ T、``NA:-T`` 解码为
  age ≥ T），凡 LSD2 无法精确表达的约束（软界/概率先验）都发出
  SemanticDegradationWarning。独立 lsd2 后端的约束同样由该集中渲染结果转换，
  转换为 lsd2 原生的 ``l()``（上界）/ ``u()``（下界）/ ``b()``（区间）语法。

- 叶节点采样日期按输入树保留，仅在确实没有日期时按"现在"（0）处理并告警
  （异时采样 / 尾型定年是 LSD2 的主要用途之一）。
"""

import re
import shlex
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, TextIO, Tuple, Union

from ..core import DatingMethod, DatingMethodRegistry
from ..core.exceptions import (
    CalibrationError,
    ConfigurationError,
    ExecutionError,
    ResultParsingError,
    SemanticDegradationWarning,
)
from ..infrastructure import ProcessRunner, get_logger
from ..infrastructure.configuration import (
    CommonConfig,
    LSD2Config,
    SoftwarePaths,
    ToolConfig,
)
from ..infrastructure.safe_io import safe_writer
from ..models import (
    AgeConstraint,
    CalibrationPoint,
    CIType,
    DatingResult,
    FixedAgeConstraint,
    GammaPriorConstraint,
    MaximumAgeConstraint,
    NodeAgeEstimate,
    PhylogeneticTree,
    SkewNormalConstraint,
    SkewTConstraint,
    SoftBoundsConstraint,
    SoftLowerBoundConstraint,
    UniformAgeConstraint,
    replace_leaf_labels_in_newick,
    strip_leading_newick_comments,
)

# LSD2 date 文件的取值轴：本适配器把校准年龄写成"相对现在的 Ma"（负值 = 过去），
# 因此叶节点日期也必须在同一轴上。日历式日期（2020-03-01 / 2020 / 2005.43）与之
# 不可混用，遇到即显式报错，而不是悄悄改单位。
_MA_INT_PATTERN = re.compile(r"^[+-]?\d+$")
_MA_DECIMAL_PATTERN = re.compile(r"^[+-]?\d+\.\d+$")
_CALENDAR_DATE_PATTERN = re.compile(r"^\d{4}(?:-\d{1,2}(?:-\d{1,2})?)?$")
# Newick 叶节点注解里的采样日期：``A[&&DATE=2020-03-01]`` / ``A[&date=-0.045]``
_TIP_COMMENT_PATTERN = re.compile(r"([^,()\[\]:;\s]+)\s*(\[[^\]]*\])")
_DATE_COMMENT_PATTERN = re.compile(
    r"\[(?:&&|&)?\s*(?:date|tip_date|sampling_date|collection_date|collect_date)"
    r"\s*=\s*([^\];]+)",
    re.IGNORECASE,
)
# LSD2 reads tree labels up to whitespace/``,()`` and date-file tokens up to
# whitespace/``(),`` -- quotes are kept verbatim (readLabel does not strip them).
# Any such character in a tip name therefore has to be replaced before writing
# the tree/date file, otherwise the date file cannot address the tree tip.
_LSD2_UNSAFE_LABEL_RE = re.compile(r"[\s,()\[\]{}\"'`;:<>]+")
_TIP_DATE_SUFFIX_SEP = "|"


@DatingMethodRegistry.register("lsd2")
class LSD2Method(DatingMethod[LSD2Config]):
    """
    LSD2 定年适配器

    特性：
    - 支持原版独立 lsd2 二进制与 IQ-TREE2 ``--date`` 两种后端
    - 约束一律经集中的 to_software_format("lsd2") 渲染（区间 / 单边 NA 语法），
      无法精确表达语义时发 SemanticDegradationWarning，绝不塌成等式约束
    - 叶节点采样日期按输入树保留，缺失才按 0（现在）处理并告警
    - 全 0 树防呆设计
    """

    def __init__(
        self,
        config: Union[ToolConfig, LSD2Config],
        output_dir: Path,
        software_paths: Optional[SoftwarePaths] = None,
        common_config: Optional[CommonConfig] = None,
    ) -> None:
        # 入口保留双形态（历史上两种调用都存在），但在交给基类之前先归一：
        # 基类把 ``self.config`` 记为 ``LSD2Config``，适配器后续只读子配置。
        # ``isinstance`` 与原先的 ``hasattr(config, "lsd2")`` 对这两种入参等价：
        # ``ToolConfig`` 必有 ``lsd2``，``LSD2Config`` 必无。
        common: Optional[CommonConfig] = common_config
        if isinstance(config, ToolConfig):
            method_config = config.lsd2
            if common is None:
                common = config.common
        else:
            method_config = config
        super().__init__(
            method_config, output_dir, software_paths, common_config=common
        )

        self.logger = get_logger()
        self._input_files: Dict[str, Path] = {}
        self._calibrations: List[CalibrationPoint] = []
        self._root_age_cal: Optional[CalibrationPoint] = None
        self._warnings: List[Any] = (
            []
        )  # 收集需要写入 DatingResult/runtime_metadata 的警告
        self._execution_seconds: float = 0.0
        self._seq_type: Optional[str] = None
        # 实际执行后端：显式 backend=lsd2 时直接走独立版；auto/iqtree 在直接
        # 调用 prepare_inputs 的传统单元测试路径默认走 IQ-TREE 通路（与旧行为
        # 一致），validate_environment 会按可执行文件存在性解析 auto。
        configured_backend = (
            (getattr(method_config, "backend", "auto") or "auto").strip().lower()
        )
        self._backend: str = "lsd2" if configured_backend == "lsd2" else "iqtree"
        self._alignment_path: Optional[Path] = None
        # Executables resolved by validate_environment() (may be an alias such as
        # lsd2_unix / iqtree when the configured bare name is not on PATH).
        self._resolved_lsd2_bin: Optional[str] = None
        self._resolved_iqtree_bin: Optional[str] = None
        # Original tip name -> LSD2-safe tip name (needed because LSD2 does not
        # strip Newick quotes and cannot read names containing whitespace).
        self._tip_name_map: Dict[str, str] = {}
        self._tree_is_rooted: bool = True

    @property
    def method_name(self) -> str:
        return "lsd2"

    def _get_iqtree_executable(self) -> str:
        """获取 IQ-TREE2 可执行文件路径，优先使用 software_paths 自定义路径。"""
        if getattr(self, "_resolved_iqtree_bin", None):
            return str(self._resolved_iqtree_bin)
        path = self.get_software_path("iqtree_bin")
        return path if path else self.config.iqtree_bin

    def _get_lsd2_executable(self) -> str:
        """获取原版独立 lsd2 可执行文件路径，优先使用 software_paths 自定义路径。"""
        if getattr(self, "_resolved_lsd2_bin", None):
            return str(self._resolved_lsd2_bin)
        path = self.get_software_path("lsd2_bin")
        return path if path else self.config.lsd2_bin

    def _get_executable(self) -> str:
        """当前后端对应的可执行文件路径。"""
        if self._backend == "lsd2":
            return self._get_lsd2_executable()
        return self._get_iqtree_executable()

    @staticmethod
    def _detect_alignment_seq_type(alignment_path: Optional[Path]) -> Optional[str]:
        """嗅探比对序列类型，返回 ``"nucleotide"`` / ``"protein"`` / ``None``。

        只看残基字母表，不做生物学推断：核酸字母表是 ``ACGTU`` 加 IUPAC 歧义码与
        缺口符；蛋白判定只用那些**不是** IUPAC 核酸歧义码的高频氨基酸字母
        （``E Q I L F P X Z``；A/C/G/D/H/K/M/N/R/S/T/V/W/Y 既可能是氨基酸也可能
        是核酸码，不能用作判据）。读不出残基或两者都不像时返回 ``None``。
        """
        if not alignment_path or not Path(alignment_path).exists():
            return None
        nucleotide_letters = set("ACGTURWSYKVHDBNnN-*?uU")
        protein_only_letters = set("EQILFPXZ")
        seen = set()
        try:
            with open(alignment_path, "r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    line = line.strip()
                    if not line or line.startswith((">", "#")):
                        continue
                    seen |= set(line.upper())
                    if seen & protein_only_letters or len(seen) > 30:
                        break
        except OSError:
            return None
        if not seen:
            return None
        seen = seen - {"0", "1"} - set(" \t.-*?u")
        if seen & protein_only_letters:
            return "protein"
        if seen and seen <= nucleotide_letters:
            return "nucleotide"
        return None

    def _resolve_model(self, alignment_path: Optional[Path]) -> str:
        """确定传给 IQ-TREE2 ``-m`` 的替换模型。

        用户显式配置的模型一律照用（只在明显与数据类型不符时报错，因为 IQ-TREE2
        此时只会丢一句 ``ERROR: File not found LG``，用户无从判断是模型选错了）；
        未配置时按比对类型自动选择：核酸 ``GTR+G``、蛋白 ``LG+G``。
        """
        seq_type = self._detect_alignment_seq_type(alignment_path)
        self._seq_type = seq_type

        explicit = (self.config.model or "").strip()
        if explicit:
            base = re.split(r"[+/]", explicit)[0].strip().upper()
            amino_acid_models = {
                "LG",
                "WAG",
                "JTT",
                "JTTDCMUT",
                "DAYHOFF",
                "MTREV",
                "MTMAM",
                "MTART",
                "MTZOA",
                "CPREV",
                "BLOSUM62",
                "BLOSUM80",
                "HONG",
                "PBREM",
                "MTZO",
                "LG45",
                "FLU",
                "INFLUENZA",
                "RTREVF93",
                "JTT1992",
            }
            if seq_type == "nucleotide" and base in amino_acid_models:
                raise ConfigurationError(
                    f"LSD2: model '{explicit}' is an amino-acid model but the alignment "
                    "looks nucleotide-based. IQ-TREE2 would abort with "
                    "'ERROR: File not found <MODEL>'. Use a nucleotide model "
                    "(e.g. 'GTR+G', 'HKY+G', 'TIM3+I+G') or leave \"model\" unset to "
                    "let PhyloDater pick one from the alignment."
                )
            if seq_type == "protein" and base in {
                "GTR",
                "HKY",
                "K2P",
                "K3PU",
                "JC",
                "F81",
                "F84",
                "TN",
                "TPM",
                "TVM",
                "TIM",
                "TIM3",
                "SYM",
            }:
                raise ConfigurationError(
                    f"LSD2: model '{explicit}' is a nucleotide model but the alignment "
                    "looks protein-based. Use an amino-acid model (e.g. 'LG+G', 'WAG+G') "
                    'or leave "model" unset.'
                )
            return explicit

        if seq_type == "protein":
            chosen = "LG+G"
        else:
            # None（无法判断）按核酸处理：PhyloDater 的主用例是 DNA 比对。
            chosen = "GTR+G"
        self.logger.info(
            f"LSD2: no substitution model configured; using '{chosen}' "
            f"based on detected alignment type ({seq_type or 'undetermined'})"
        )
        return chosen

    @staticmethod
    def _find_executable(
        runner: ProcessRunner, configured: str, aliases: Tuple[str, ...]
    ) -> Optional[str]:
        """Return a runnable command: *configured* first, then known aliases.

        Aliases are only tried for a bare command name (never for an explicit
        path) and skipping the configured name itself.  This lets the default
        names work across distributions (e.g. ``lsd2_unix`` from the official
        release archive, ``iqtree`` instead of ``iqtree2``).
        """
        if runner.check_executable(configured):
            return configured
        if any(sep in configured for sep in ("/", "\\")):
            return None
        for alias in aliases:
            if alias == configured:
                continue
            if runner.check_executable(alias):
                return alias
        return None

    def validate_environment(self) -> bool:
        """检测 LSD2 后端是否可用并解析实际执行后端。

        ``backend="auto"`` 时优先使用原版独立 lsd2（``lsd2_bin``），找不到再回退
        IQ-TREE2 的 ``--date`` 通路。显式指定 ``backend="lsd2"`` 或 ``"iqtree"``
        时只检查对应可执行文件，不会悄悄换后端。
        """
        runner = ProcessRunner()
        requested = (getattr(self.config, "backend", "auto") or "auto").strip().lower()
        lsd2_exe = self._get_lsd2_executable()
        iqtree_exe = self._get_iqtree_executable()

        lsd2_found = self._find_executable(runner, lsd2_exe, ("lsd2", "lsd2_unix"))
        iqtree_found = self._find_executable(runner, iqtree_exe, ("iqtree2", "iqtree"))

        chosen: Optional[Tuple[str, str]] = None
        if requested == "lsd2":
            if lsd2_found:
                chosen = ("lsd2", lsd2_found)
            else:
                self.logger.warning(f"LSD2 (standalone) not found: {lsd2_exe}")
        elif requested == "iqtree":
            if iqtree_found:
                chosen = ("iqtree", iqtree_found)
            else:
                self.logger.warning(f"IQ-TREE2 not found: {iqtree_exe}")
        else:
            if lsd2_found:
                chosen = ("lsd2", lsd2_found)
            elif iqtree_found:
                chosen = ("iqtree", iqtree_found)
            else:
                self.logger.warning(
                    "Neither standalone LSD2 "
                    f"({lsd2_exe}) nor IQ-TREE2 ({iqtree_exe}) found"
                )

        if chosen is None:
            return False

        backend, executable = chosen
        self._backend = backend
        if backend == "lsd2":
            self._resolved_lsd2_bin = executable
            version = runner.get_version(executable, "-V")
            self.software_version = version or f"lsd2 binary {executable}"
            self.logger.info(
                f"LSD2 standalone detected: {self.software_version} "
                f"(backend=lsd2, executable={executable})"
            )
        else:
            self._resolved_iqtree_bin = executable
            version = runner.get_version(executable, "--version")
            self.software_version = version or None
            self.logger.info(
                f"IQ-TREE2 detected: {version or 'unknown version'} (backend=iqtree)"
            )
        return True

    def _build_tip_name_map(self, tree: PhylogeneticTree) -> Dict[str, str]:
        """Build an original -> LSD2-safe tip-name mapping.

        LSD2's Newick reader keeps quotes as part of the taxon label and its date
        file tokenizer splits on whitespace, so quoted labels or labels containing
        spaces/parentheses/commas can never be matched between the tree file and
        the ``-d`` date file.  Names that are already LSD2-safe keep their exact
        spelling (``A|-0.045`` keeps the ``|`` date suffix); unsafe names are
        sanitized and de-duplicated.  ``parse_results`` restores the original
        names in the returned dated tree.
        """
        mapping: Dict[str, str] = {}
        used: set = set()
        for name in getattr(tree, "tip_names", None) or []:
            safe = _LSD2_UNSAFE_LABEL_RE.sub("_", str(name)).strip().strip("_")
            if not safe:
                safe = "tip"
            candidate = safe
            suffix = 1
            while candidate in used:
                suffix += 1
                candidate = f"{safe}_{suffix}"
            mapping[name] = candidate
            used.add(candidate)
        self._tip_name_map = mapping
        return mapping

    def _mapped_tip(self, name: str) -> str:
        mapping: Dict[str, str] = getattr(self, "_tip_name_map", None) or {}
        return str(mapping.get(name, name))

    def _mapped_pair(self, pair: Optional[Any]) -> Optional[Tuple[str, str]]:
        if not pair or len(pair) < 2:
            return None
        values = [self._mapped_tip(str(t)) for t in pair]
        return values[0], values[1]

    def _mapped_calibrations(self) -> List[CalibrationPoint]:
        """Return calibrations whose ``mrca_leaf_pair`` uses LSD2-safe tip names."""
        import copy

        mapping = getattr(self, "_tip_name_map", None) or {}
        if not mapping or all(k == v for k, v in mapping.items()):
            return self._calibrations
        mapped: List[CalibrationPoint] = []
        for cal in self._calibrations:
            clone = copy.copy(cal)
            pair = self._mapped_pair(cal.mrca_leaf_pair)
            if pair is not None:
                clone.mrca_leaf_pair = pair
            mapped.append(clone)
        return mapped

    def _write_lsd2_tree(self, tree: PhylogeneticTree, path: Path) -> None:
        """Write the input tree canonicalized for LSD2 (no internal labels/quotes)."""
        mapping = self._tip_name_map or {
            name: name for name in (getattr(tree, "tip_names", None) or [])
        }
        # ``with_renamed_leaves`` rebuilds the Newick from the parsed tree, which
        # strips unnecessary quotes (DendroPy/other writers quote labels even when
        # LSD2 would read them without quotes).
        canonical = tree
        try:
            if hasattr(tree, "with_renamed_leaves"):
                canonical = tree.with_renamed_leaves(mapping)
            if hasattr(canonical, "without_internal_labels"):
                canonical = canonical.without_internal_labels()
        except Exception:
            canonical = tree
        canonical.write(path)

    def _get_root_representative_leaves(
        self, tree: PhylogeneticTree
    ) -> Tuple[str, str]:
        """从根节点的两个子树各取一片叶子。

        先用 dendropy（本项目的核心解析后端，在 ete3 因 Python>=3.13 移除 ``cgi``
        而不可导入的解释器上依然可用）定位根分裂；失败再试 ete3；两者都不行才退回
        "前两片叶"并显式告警——因为名字顺序上的前两片叶很可能同侧，会把根校准
        挂到错误的节点上。
        """
        newick = getattr(tree, "newick", None) or ""
        if newick:
            try:
                from dendropy import Tree as _DendropyTree

                parsed = _DendropyTree.get(
                    data=newick, schema="newick", preserve_underscores=True
                )
                children = list(parsed.seed_node.child_nodes())
                if len(children) < 2:
                    raise ValueError(f"root has only {len(children)} child node(s)")
                if len(children) > 2:
                    self.logger.warning(
                        f"LSD2: the input tree has {len(children)} children at the root "
                        "(an unrooted trifurcation), so which pair straddles the true "
                        "root is ambiguous; the root calibration is written on the "
                        "first two subtrees. Root the tree explicitly if this matters."
                    )
                leaves = []
                for child in children[:2]:
                    child_leaves = list(child.leaf_nodes())
                    if child_leaves and child_leaves[0].taxon is not None:
                        leaves.append(str(child_leaves[0].taxon.label))
                if len(leaves) == 2:
                    return leaves[0], leaves[1]
                raise ValueError("could not pick one leaf per root subtree")
            except Exception as e:
                self.logger.debug(f"dendropy root-split lookup failed: {e}")

        try:
            from ete3 import Tree

            et = Tree(strip_leading_newick_comments(newick), format=1)
            root = et.get_tree_root()
            children = [ch for ch in root.children if not ch.is_leaf()]
            if len(children) < 2:
                children = root.children
            leaves = []
            for ch in children[:2]:
                leaf = next(ch.iter_leaves(), None)
                if leaf is not None:
                    leaves.append(leaf.name)
            if len(leaves) == 2:
                return leaves[0], leaves[1]
        except Exception as e:
            self.logger.warning(f"Could not pick root representative leaves: {e}")

        names = tree.tip_names[:2]
        if len(names) < 2:
            raise CalibrationError(
                "LSD2: cannot determine the two root-representative leaves because "
                f"the tree has fewer than 2 tips (got {len(names)})."
            )
        self.logger.warning(
            "LSD2: could not identify the root split via ete3; falling back to the "
            f"first two tips ({names[0]!r}, {names[1]!r}) as the root-representative "
            "leaf pair. If these two tips are not on opposite sides of the root, the "
            "root calibration will constrain the WRONG node. Verify the generated "
            "constraints.date file, or install a working ete3/ete4."
        )
        return names[0], names[1]

    @staticmethod
    def _classify_date_token(token: str) -> Optional[str]:
        """判定日期写法的轴向。

        Returns:
            ``"ma"``      —— 可直接写入 date 文件的相对时间数值（``0``、``-0.045``、
                ``-100`` 这类"距今多少 Ma"的写法）
            ``"calendar"`` —— 日历写法（``2020`` / ``2020-03`` / ``2020-03-01`` /
                ``2005.43``），与本适配器输出的 Ma 轴节点约束不可混用
            ``None``      —— 不像日期（例如登录号尾段 ``GCA_0001`` 之后的整数），
                按"该叶没有提供日期"处理，避免把名字里的数字当成日期
        """
        token = (token or "").strip().strip('"').strip("'")
        if not token:
            return None
        if _CALENDAR_DATE_PATTERN.match(token):
            return "calendar"
        if _MA_DECIMAL_PATTERN.match(token):
            integer_part = token.lstrip("+-").split(".")[0]
            # 2005.43 这类十进历年属于日历轴；0.045 / -0.045 属于 Ma 轴
            return "calendar" if len(integer_part) == 4 else "ma"
        if _MA_INT_PATTERN.match(token):
            bare = token.lstrip("+-")
            if token.startswith("-") or bare == "0":
                return "ma"
            return "calendar" if len(bare) == 4 else None
        return None

    def _extract_tip_sampling_dates(
        self, tree: PhylogeneticTree
    ) -> Tuple[Dict[str, str], Dict[str, str]]:
        """从输入树里读取叶节点的真实采样日期。

        支持两种上游写法（都是 IQ-TREE2/LSD2 生态里的通行写法）：

        1. 分类名尾随 ``|`` 的日期后缀（``--date TAXNAME`` 约定的分隔符）：
           ``EPI_ISL_12345|-0.045`` 或 ``hCoV/Wuhan|2019-12-31``。
        2. Newick 叶节点注解：``A[&&DATE=-0.045]`` / ``A[&date=-0.045]``。

        Returns:
            (numeric, calendar)：两个 ``{叶节点名: 日期串}`` 字典。``numeric`` 可直接
            写入 date 文件；``calendar`` 为轴向冲突项，由调用方显式报错。
        """
        tips = list(getattr(tree, "tip_names", None) or [])
        newick = getattr(tree, "newick", None) or ""

        comment_dates: Dict[str, str] = {}
        if newick:
            for match in _TIP_COMMENT_PATTERN.finditer(newick):
                label, comment = match.group(1), match.group(2)
                date_match = _DATE_COMMENT_PATTERN.search(comment)
                if not date_match:
                    continue
                value = date_match.group(1).strip()
                if value:
                    comment_dates.setdefault(label, value)

        numeric: Dict[str, str] = {}
        calendar: Dict[str, str] = {}
        for tip in tips:
            candidates: List[str] = []
            if "|" in tip:
                candidates.append(tip.rsplit("|", 1)[1])
            annotated = comment_dates.get(tip)
            if annotated is not None:
                candidates.append(annotated)
            for token in candidates:
                kind = self._classify_date_token(token)
                if kind == "ma":
                    numeric[tip] = token.strip().strip('"').strip("'")
                    break
                if kind == "calendar":
                    calendar[tip] = token.strip().strip('"').strip("'")
                    break
        return numeric, calendar

    def _warn_if_cannot_represent_exactly(
        self, constraint: AgeConstraint, cal_name: str, value_str: str
    ) -> None:
        """LSD2 date 文件只能表达"点 / 硬区间 / 硬单边界"。

        凡输入是软界或概率先验，都发一条 SemanticDegradationWarning 说明被写成了什么，
        使"不等式被改写"这件事在日志与结果对象里都可见（对齐 pathd8/wlogdate 的既有做法）。
        """
        if isinstance(constraint, (FixedAgeConstraint, UniformAgeConstraint)):
            # 点校准 -> -T，均匀区间 -> -老界:-新界，均为精确表达
            return

        if isinstance(constraint, SoftLowerBoundConstraint):
            msg = (
                f"LSD2 cannot represent a soft lower bound: calibration '{cal_name}' "
                f"({constraint.describe()}) was written as the HARD one-sided bound "
                f"'{value_str}'. Ages older than {constraint.min_age} Ma are now "
                "impossible instead of merely unlikely."
            )
        elif isinstance(constraint, MaximumAgeConstraint):
            msg = (
                f"LSD2 cannot represent a soft upper bound: calibration '{cal_name}' "
                f"({constraint.describe()}) was written as the HARD one-sided bound "
                f"'{value_str}'. Ages younger than {constraint.max_age} Ma are now "
                "impossible instead of merely unlikely."
            )
        elif isinstance(constraint, SoftBoundsConstraint):
            msg = (
                f"LSD2 cannot represent soft bounds: calibration '{cal_name}' "
                f"({constraint.describe()}) was written as the HARD interval "
                f"'{value_str}'; the probability mass outside the interval is lost."
            )
        elif isinstance(
            constraint, (GammaPriorConstraint, SkewNormalConstraint, SkewTConstraint)
        ):
            msg = (
                f"LSD2 cannot represent probabilistic priors: calibration "
                f"'{cal_name}' ({constraint.describe()}) was written as the hard "
                f"95%-interval '{value_str}' derived from the prior quantiles."
            )
        else:
            msg = (
                f"LSD2 has no exact representation for calibration '{cal_name}' "
                f"({constraint.describe()}); written as '{value_str}'."
            )

        self.logger.warning(msg, category=SemanticDegradationWarning)
        self._warnings.append(SemanticDegradationWarning(msg))

    def _constraint_value_for_lsd2(
        self, constraint: Optional[AgeConstraint], cal_name: str
    ) -> str:
        """把约束渲染为 LSD2 date 文件的取值串（集中走 to_software_format）。

        Raises:
            CalibrationError: 约束缺失或无法渲染时不再静默丢点，而是显式失败。
        """
        if constraint is None:
            raise CalibrationError(
                f"LSD2: calibration '{cal_name}' has no age_constraint and cannot be "
                "written to the date file."
            )
        try:
            value_str = constraint.to_software_format("lsd2")
        except Exception as e:
            raise CalibrationError(
                f"LSD2: cannot convert the age constraint of calibration "
                f"'{cal_name}' ({type(constraint).__name__}) to LSD2 format: {e}"
            ) from e
        if not value_str or not value_str.strip():
            raise CalibrationError(
                f"LSD2: age constraint of calibration '{cal_name}' rendered to an "
                "empty LSD2 date value."
            )
        value: str = value_str.strip()
        self._warn_if_cannot_represent_exactly(constraint, cal_name, value)
        return value

    def _resolve_tip_dates(
        self, tree: PhylogeneticTree
    ) -> Tuple[List[str], Dict[str, str], List[str]]:
        """解析叶节点采样日期，校验轴向并发出缺失日期告警。

        Returns:
            (tips, numeric, undated)：全部叶名、带 Ma 轴日期的叶名→日期串、
            未带日期（按 0 处理）的叶名列表。
        """
        tips = list(tree.tip_names)
        numeric, calendar = self._extract_tip_sampling_dates(tree)

        if calendar:
            examples = ", ".join(
                f"{name}|...{value}" if "|" in name else f"{name}={value}"
                for name, value in list(calendar.items())[:5]
            )
            raise CalibrationError(
                f"LSD2: {len(calendar)} tip(s) carry CALENDAR sampling dates "
                f"(e.g. {examples}), but this adapter writes node calibrations as "
                "Ma relative to the present, so the two axes cannot share one date "
                "file. Convert the tip dates to the Ma axis (e.g. 'A|-0.045' for a "
                "sample taken 45 ka ago), or pass IQ-TREE's own date handling via "
                "lsd2.date_options and provide constraints in the same unit."
            )

        undated = [tip for tip in tips if tip not in numeric]
        if undated:
            preview = ", ".join(undated[:5])
            suffix = "..." if len(undated) > 5 else ""
            msg = (
                f"LSD2: {len(undated)}/{len(tips)} tip(s) carry no sampling date and "
                f"were written as 0 Ma (contemporaneous sampling): {preview}{suffix}. "
                "Heterochronous (tip-dating) analyses need the real sampling dates in "
                "the tree (name suffix after '|' or a [&&DATE=...] annotation); "
                "otherwise rate and age estimates assume a single sampling time."
            )
            self.logger.warning(msg, category=SemanticDegradationWarning)
            self._warnings.append(SemanticDegradationWarning(msg))
        elif numeric:
            self.logger.info(
                f"LSD2: preserved the sampling dates of all {len(numeric)} tip(s) "
                "from the input tree."
            )
        return tips, numeric, undated

    def _write_tip_date_lines(
        self, f: TextIO, tree: PhylogeneticTree
    ) -> Tuple[int, int]:
        """写叶节点日期行：有日期用真实值，无日期按 0（现在）并告警。

        Returns:
            (dated, undated) 计数。
        """
        tips, numeric, undated = self._resolve_tip_dates(tree)
        for tip in tips:
            label = self._mapped_tip(tip)
            f.write(f"{label}\t{numeric.get(tip, 0)}\n")
        return len(numeric), len(undated)

    def _standalone_constraint_value(
        self, constraint: Optional[AgeConstraint], cal_name: str
    ) -> str:
        """把约束转换原版 lsd2 date 文件的原生值语法。

        ``to_software_format("lsd2")`` 渲染的 IQ-TREE 语法与独立 lsd2 共用同一
        "负值 = 过去"轴，只需换写法：

        - ``-T``（固定年龄）→ ``-T``（即 ``mrca(...) -T``，固定日期）
        - ``-max:-min``（硬区间）→ ``b(-max,-min)``（date ∈ [-max, -min]）
        - ``-max:NA``（年龄 ≤ max）→ ``l(-max)``（date ≥ -max，不能更年轻）
        - ``NA:-min``（年龄 ≥ min）→ ``u(-min)``（date ≤ -min，不能更老）
        """
        value = self._constraint_value_for_lsd2(constraint, cal_name)
        parts = [part.strip() for part in value.split(":")]
        if len(parts) == 1:
            return parts[0]
        if len(parts) != 2 or not parts[0] or not parts[1]:
            raise CalibrationError(
                f"LSD2 standalone: cannot convert rendered date constraint "
                f"'{value}' of calibration '{cal_name}' to lsd2 syntax."
            )
        left, right = parts
        left_na = left.upper() == "NA"
        right_na = right.upper() == "NA"
        if left_na and right_na:
            raise CalibrationError(
                f"LSD2 standalone: calibration '{cal_name}' rendered to an "
                "unbounded constraint 'NA:NA'; at least one bound is required."
            )
        if left_na:
            return f"u({right})"
        if right_na:
            return f"l({left})"
        return f"b({left},{right})"

    def prepare_inputs(
        self,
        tree: PhylogeneticTree,
        calibrations: List[CalibrationPoint],
        alignment_path: Optional[Path] = None,
    ) -> Dict:
        """生成当前后端的 LSD2 输入文件。"""
        self._build_tip_name_map(tree)
        try:
            self._tree_is_rooted = bool(tree.is_rooted)
        except Exception:
            self._tree_is_rooted = True
        if self._backend == "lsd2":
            return self._prepare_inputs_standalone(tree, calibrations, alignment_path)
        return self._prepare_inputs_iqtree(tree, calibrations, alignment_path)

    def _prepare_inputs_iqtree(
        self,
        tree: PhylogeneticTree,
        calibrations: List[CalibrationPoint],
        alignment_path: Optional[Path] = None,
    ) -> Dict:
        """
          生成 LSD2 输入文件（树 + IQ-TREE2 ``--date`` 采样时间/约束文件）。

          date 文件行格式（与初代 run_lsd2.py 及 IQ-TREE2 手册 §8.7-8.8 一致）：
            叶节点      ``tip<TAB>date``
            内部节点    ``tip1,tip2<TAB>value``，value 为 ``-T``（点）、
            ``-老界:-新界``（区间）、``-T:NA``（上界，年龄 ≤ T）/ ``NA:-T``
        （下界，年龄 ≥ T）（单边；语义已用 IQ-TREE 2.x/3.x 实测回读确认）。
        """
        self._calibrations = calibrations
        self._warnings = []

        if not calibrations:
            raise CalibrationError(
                "LSD2 requires at least one calibration point (a root or internal "
                "node age constraint) to infer absolute dates."
            )

        # 准备树文件（标签规整为 LSD2 可读形式，避免引号/空白导致日期文件对不上）
        tree_file = self.work_dir / "input_tree.nwk"
        self._write_lsd2_tree(tree, tree_file)

        # 生成约束文件（采样时间文件）
        constraints_file = self.work_dir / "constraints.date"

        self._root_age_cal = None
        root_cals = [c for c in calibrations if c.is_root_node]
        if len(root_cals) > 1:
            dropped = ", ".join(
                str(c.name) for c in root_cals[1:] if getattr(c, "name", None)
            )
            self.logger.warning(
                f"LSD2: {len(root_cals)} root calibrations given; only "
                f"'{root_cals[0].name}' is written and the rest "
                f"({dropped or 'unnamed'}) are ignored."
            )

        written = 0
        with safe_writer(constraints_file) as f:
            # 叶节点日期：有则用真实采样日期，无则按"现在"（0 Ma）并告警。
            self._write_tip_date_lines(f, tree)

            # 根节点约束：用跨根的两个代表叶表达根日期。
            if root_cals:
                root_cal = root_cals[0]
                self._root_age_cal = root_cal
                value_str = self._constraint_value_for_lsd2(
                    root_cal.age_constraint, root_cal.name
                )
                rt1, rt2 = self._get_root_representative_leaves(tree)
                rt1, rt2 = self._mapped_tip(rt1), self._mapped_tip(rt2)
                f.write(f"{rt1},{rt2}\t{value_str}\n")
                written += 1

            for cal in calibrations:
                if cal.is_root_node:
                    continue
                if not cal.mrca_leaf_pair:
                    self.logger.warning(
                        f"Skipping calibration '{cal.name}' in LSD2: no mrca_leaf_pair"
                    )
                    continue

                value_str = self._constraint_value_for_lsd2(
                    cal.age_constraint, cal.name
                )
                tips_str = ",".join(
                    self._mapped_tip(str(t)) for t in cal.mrca_leaf_pair
                )
                f.write(f"{tips_str}\t{value_str}\n")
                written += 1

        if written == 0:
            raise CalibrationError(
                "LSD2: no valid calibrations written. "
                "Check that each calibration has an age constraint and a "
                "mrca_leaf_pair (two representative leaves per MRCA node)."
            )

        # 复制序列文件到工作目录（IQ-TREE --s 参数需要在 cwd 下找到）
        alignment_copy = None
        if alignment_path and alignment_path.exists():
            alignment_copy = self.work_dir / "alignment.fasta"
            import shutil

            shutil.copy2(alignment_path, alignment_copy)

        self._input_files = {
            "tree": tree_file,
            "constraints": constraints_file,
        }
        # 比对是可选输入：没有比对时不要往“文件字典”里塞 None。
        # 下游两个读取处（本适配器的 execute 与基类 cleanup 的归档）都按
        # 路径对待这些条目；旧写法会让 ``Optional[Path]`` 混进 Dict[str, Path]。
        resolved_alignment = alignment_copy or alignment_path
        if resolved_alignment is not None:
            self._input_files["alignment"] = resolved_alignment

        self.logger.info(f"Generated LSD2 constraint file: {constraints_file}")
        return self._input_files

    def _prepare_inputs_standalone(
        self,
        tree: PhylogeneticTree,
        calibrations: List[CalibrationPoint],
        alignment_path: Optional[Path] = None,
    ) -> Dict:
        """生成原版独立 lsd2 的输入文件（树 + lsd2 原生 date 文件）。

        date 文件格式（见 lsd2 手册 / examples）：
            第 1 行：后续行数 N
            叶节点：``tip<TAB>date``（Ma 轴：tip=0 表示现在）
            节点约束：``mrca(tip1,tip2) <value>``，value 为
              ``-T``（固定日期）/ ``l(-T)``（date ≥ -T，年龄 ≤ T）/
              ``u(-T)``（date ≤ -T，年龄 ≥ T）/ ``b(-max,-min)``（区间）。
        """
        self._calibrations = calibrations
        self._warnings = []
        self._alignment_path = (
            Path(alignment_path)
            if alignment_path and Path(alignment_path).exists()
            else None
        )

        if not calibrations:
            raise CalibrationError(
                "LSD2 requires at least one calibration point (a root or internal "
                "node age constraint) to infer absolute dates."
            )

        tree_file = self.work_dir / "input_tree.nwk"
        self._write_lsd2_tree(tree, tree_file)
        constraints_file = self.work_dir / "constraints.date"

        self._root_age_cal = None
        root_cals = [c for c in calibrations if c.is_root_node]
        if len(root_cals) > 1:
            dropped = ", ".join(
                str(c.name) for c in root_cals[1:] if getattr(c, "name", None)
            )
            self.logger.warning(
                f"LSD2: {len(root_cals)} root calibrations given; only "
                f"'{root_cals[0].name}' is written and the rest "
                f"({dropped or 'unnamed'}) are ignored."
            )

        tips, numeric, _undated = self._resolve_tip_dates(tree)
        lines: List[str] = [
            f"{self._mapped_tip(tip)}\t{numeric.get(tip, 0)}" for tip in tips
        ]
        written = 0

        if root_cals:
            root_cal = root_cals[0]
            self._root_age_cal = root_cal
            value_str = self._standalone_constraint_value(
                root_cal.age_constraint, root_cal.name
            )
            rt1, rt2 = self._get_root_representative_leaves(tree)
            rt1, rt2 = self._mapped_tip(rt1), self._mapped_tip(rt2)
            lines.append(f"mrca({rt1},{rt2}) {value_str}")
            written += 1

        for cal in calibrations:
            if cal.is_root_node:
                continue
            if not cal.mrca_leaf_pair:
                self.logger.warning(
                    f"Skipping calibration '{cal.name}' in LSD2: no mrca_leaf_pair"
                )
                continue
            value_str = self._standalone_constraint_value(cal.age_constraint, cal.name)
            tips_str = ",".join(self._mapped_tip(str(t)) for t in cal.mrca_leaf_pair)
            lines.append(f"mrca({tips_str}) {value_str}")
            written += 1

        if written == 0:
            raise CalibrationError(
                "LSD2: no valid calibrations written. "
                "Check that each calibration has an age constraint and a "
                "mrca_leaf_pair (two representative leaves per MRCA node)."
            )

        with safe_writer(constraints_file) as f:
            f.write(f"{len(lines)}\n")
            for line in lines:
                f.write(f"{line}\n")

        self._input_files = {
            "tree": tree_file,
            "constraints": constraints_file,
        }
        if self._alignment_path is not None:
            self._input_files["alignment"] = self._alignment_path

        self.logger.info(
            f"Generated standalone lsd2 date file: {constraints_file} "
            f"({len(lines)} date entries, {written} node constraint(s))"
        )
        return self._input_files

    def execute(self) -> bool:
        """执行 LSD2 分析（按实际后端分派）。"""
        if self._backend == "lsd2":
            return self._execute_standalone()
        return self._execute_iqtree()

    def _execute_iqtree(self) -> bool:
        """使用 IQ-TREE2 ``--date`` 集成通路执行 LSD2 分析。"""
        tree_file = self._input_files["tree"]
        constraints_file = self._input_files["constraints"]
        alignment_path = self._input_files.get("alignment")

        if not alignment_path or not Path(alignment_path).exists():
            raise ExecutionError("Missing alignment file for LSD2 analysis")

        # 构建 IQ-TREE2 命令 — 参数顺序与初代 run_lsd2.py 完全一致（已验证工作）
        # 注意：--date 工作流必须显式传 -m，否则 IQ-TREE2 会跑 modelFinder
        # 遍历全部蛋白模型（默认 1232 个），在较大的比对上极慢。
        model = self._resolve_model(alignment_path)
        cmd = [
            self._get_executable(),
            "-s",
            alignment_path.name,
            "-te",
            tree_file.name,
            "--date",
            constraints_file.name,
            "-m",
            model,
            "-pre",
            "lsd2_run",
        ]

        # --clock-sd / --date-outlier are IQ-TREE's own --date options. They
        # were accepted by the config/CLI but never forwarded, so the documented
        # knobs had no effect. Forward them now (date_options still comes last,
        # so an explicit override there wins).
        cmd += ["--clock-sd", str(self.config.clock_sd)]
        date_outlier = getattr(self.config, "date_outlier", None)
        if date_outlier is not None and str(date_outlier).strip():
            cmd += ["--date-outlier", str(date_outlier).strip()]
        if self.config.date_options:
            cmd += shlex.split(self.config.date_options)

        self.logger.info(f"Executing: {' '.join(cmd[:])} ...")

        runner = ProcessRunner(
            cwd=self.work_dir, timeout=self.common_config.timeout or 7200
        )
        started = time.monotonic()
        result = runner.run(cmd)
        self._execution_seconds = time.monotonic() - started

        if result.returncode != 0:
            raise ExecutionError(
                f"LSD2 execution failed (returncode={result.returncode}): {result.stderr}"
            )

        # 输出文件在 work_dir/lsd2_run.timetree.nex/.nwk/.lsd
        timetree_nex = self.work_dir / "lsd2_run.timetree.nex"
        timetree_nwk = self.work_dir / "lsd2_run.timetree.nwk"
        timetree_lsd = self.work_dir / "lsd2_run.timetree.lsd"
        if not timetree_nex.exists():
            tail = "\n".join((result.stdout or "").splitlines()[-15:])
            raise ExecutionError(
                "IQ-TREE finished without producing a time tree "
                f"({timetree_nex.name}). Some IQ-TREE builds (notably 3.0.x) "
                "accept --date but silently run plain tree reconstruction instead "
                "of LSD dating. Upgrade IQ-TREE (>= 3.1.x) or use the standalone "
                "LSD2 backend (backend=lsd2).\n--- IQ-TREE output tail ---\n" + tail
            )
        self._input_files["timetree_nex"] = timetree_nex
        self._input_files["timetree_nwk"] = timetree_nwk
        self._input_files["timetree_lsd"] = timetree_lsd
        self._input_files["log_file"] = self.work_dir / "lsd2_run.log"

        self.logger.success("LSD2 execution completed")
        return True

    def _resolve_sequence_length(self, alignment_path: Optional[Path]) -> int:
        """为独立 lsd2 的 ``-s`` 确定序列长度。"""
        if self.config.sequence_length:
            return int(self.config.sequence_length)
        if alignment_path and Path(alignment_path).exists():
            try:
                from ..infrastructure import AlignmentMetadataExtractor

                metadata = AlignmentMetadataExtractor().extract(Path(alignment_path))
                length = int(getattr(metadata, "sequence_length", 0) or 0)
                if length > 0:
                    return length
            except Exception as e:
                self.logger.warning(
                    f"LSD2 standalone: could not read sequence length from "
                    f"alignment ({e}); assuming 1000."
                )
        msg = (
            "LSD2 standalone: no alignment or lsd2.sequence_length provided; "
            "assuming sequence length = 1000. This value is passed via `-s` and "
            "scales rate/variance estimates and the short-branch collapsing "
            "threshold. Provide an alignment or set sequence_length for reproducible "
            "results."
        )
        self.logger.warning(msg, category=SemanticDegradationWarning)
        self._warnings.append(SemanticDegradationWarning(msg))
        return 1000

    def _execute_standalone(self) -> bool:
        """使用原版独立 lsd2 二进制执行分析。"""
        tree_file = self._input_files["tree"]
        constraints_file = self._input_files["constraints"]
        alignment_path = self._input_files.get("alignment") or self._alignment_path
        seq_len = self._resolve_sequence_length(alignment_path)

        out_prefix = "lsd2_run"
        extra_options = (
            shlex.split(self.config.lsd2_options) if self.config.lsd2_options else []
        )
        cmd = [
            self._get_executable(),
            "-i",
            tree_file.name,
            "-d",
            constraints_file.name,
            "-s",
            str(seq_len),
            "-o",
            out_prefix,
        ]
        # Standard LSD2 refuses an unrooted input tree unless asked to estimate
        # the root (-r a).  The IQ-TREE backend always passes "-r a"; mirror that
        # for unrooted trees here while leaving rooted trees untouched.
        if not getattr(self, "_tree_is_rooted", True) and "-r" not in extra_options:
            cmd += ["-r", "a"]
        cmd += extra_options

        self.logger.info(f"Executing: {' '.join(cmd)} ...")
        runner = ProcessRunner(
            cwd=self.work_dir, timeout=self.common_config.timeout or 7200
        )
        started = time.monotonic()
        result = runner.run(cmd)
        self._execution_seconds = time.monotonic() - started

        log_path = self.work_dir / "lsd2_run.log"
        with safe_writer(log_path) as f:
            f.write(result.stdout or "")
            if result.stderr:
                f.write("\n--- stderr ---\n")
                f.write(result.stderr)

        if result.returncode != 0:
            tail = "\n".join((result.stdout or "").splitlines()[-20:])
            raise ExecutionError(
                f"LSD2 standalone execution failed (returncode={result.returncode}). "
                f"Command: {' '.join(cmd)}\n--- last output ---\n{tail}\n"
                f"--- stderr ---\n{result.stderr}"
            )

        result_file = self.work_dir / out_prefix
        nex_file = self.work_dir / f"{out_prefix}.date.nexus"
        nwk_file = self.work_dir / f"{out_prefix}.nwk"
        if not nex_file.exists() or not result_file.exists():
            raise ExecutionError(
                "LSD2 standalone finished without producing the expected output "
                f"files ({nex_file.name}, {result_file.name}). "
                f"Check {log_path} for details."
            )

        result_text = result_file.read_text(errors="replace")
        if "not enough input date information" in result_text.lower():
            msg = (
                "LSD2 standalone: the dating problem is underdetermined (LSD2 "
                "reported 'not enough input date information'); the reported node "
                "dates are the average of lower/upper solutions and depend on the "
                "arbitrary rate scaling. Add more calibrations for a unique solution."
            )
            self.logger.warning(msg, category=SemanticDegradationWarning)
            self._warnings.append(SemanticDegradationWarning(msg))

        self._input_files["result"] = result_file
        self._input_files["timetree_nex"] = nex_file
        self._input_files["timetree_nwk"] = nwk_file
        self._input_files["log_file"] = log_path

        self.logger.success("LSD2 standalone execution completed")
        return True

    @staticmethod
    def _extract_tree_newick(text: str) -> str:
        """从 NEXUS 树文件文本中取出 Newick 字符串（含 ``[&date=...]`` 注解）。

        独立 lsd2 的 ``.date.nexus`` 是 ``#NEXUS / Begin trees; tree 1 = (...);``
        形式；直接作为 ``dated_tree_newick`` 交给下游会让"newick"字段变成 NEXUS。
        若文本本身就是 Newick（旧 IQ-TREE 中间文件/测试夹具），原样返回。
        """
        stripped = text.strip()
        if not stripped:
            return stripped
        lowered = stripped.lower()
        if stripped.startswith("#NEXUS") or "begin trees" in lowered:
            match = re.search(r"tree\s+[^\s=]+\s*=\s*", stripped, re.IGNORECASE)
            if match:
                start = stripped.find("(", match.end())
                if start != -1:
                    depth = 0
                    for i in range(start, len(stripped)):
                        ch = stripped[i]
                        if ch == "(":
                            depth += 1
                        elif ch == ")":
                            depth -= 1
                            if depth == 0:
                                semi = stripped.find(";", i)
                                if semi != -1:
                                    return stripped[start : semi + 1].strip()
                                return stripped[start:].strip()
        return stripped

    def parse_results(self) -> DatingResult:
        """解析 LSD2 输出

        LSD2/IQ-TREE2 输出的时间树是 chronogram：根节点年龄 = 0，向叶节点方向递增，
        年龄编码在分支长度的累加中。IQ-TREE2 同时在每个节点的 ``[&date="..."]``
        注解中直接写入该节点的绝对时间（负值表示距今，即 ``date = 根年龄 −
        distance_from_root``）。原版独立 lsd2 的 ``<prefix>.date.nexus`` 以同样
        的 ``[&date="..."]`` 注解给出节点时间（tips=0，内部节点为负的 Ma 值）。

        解析按以下优先级：
        1. 主路径：全树解析 ``[&date=...]`` 注解（每节点都有），直接得到节点时间（取
           ``−date`` 转为正值的 Ma）。
        2. 回退路径：若注解解析失败，按 MRCA 拓扑以 root-to-node 距离解码年龄
           （``_extract_chronogram_ages``）。

        LSD2 输出通常不含内部节点 label，故匹配校准 MRCA 的节点以校准点名作键，
        其余带 label 的节点用 label，未命名内部节点用 ``internal_node_<序号>``。
        """
        from dendropy import Tree as _DendropyTree

        dated_tree_newick = ""
        source_path = None

        # 优先从 NEXUS 解析，回退到 NWK
        nex_path = self._input_files.get("timetree_nex")
        if nex_path and Path(nex_path).exists():
            source_path = nex_path
        if not source_path:
            nwk_path = self._input_files.get("timetree_nwk")
            if nwk_path and Path(nwk_path).exists():
                source_path = nwk_path

        if not source_path:
            raise ResultParsingError("LSD2 timetree output not found")

        with open(source_path) as f:
            raw_tree_text = f.read().strip()
        dated_tree_newick = self._extract_tree_newick(raw_tree_text)

        # ------------------------------------------------------------------
        # 主路径：全树解析 [&date=...] 注解。IQ-TREE2 默认 .timetree.nex 的每
        # 个节点都携带 ``[&date="..."]`` 注解，即该节点的绝对时间（负 = 距今）。
        #
        # 注意：node_ages 必须在 schema 循环**内部**重置，否则第一次尝试（nexus）
        # 中途抛异常时已填入的残片会留在字典里，而第二次尝试（newick）的同名键
        # 因 "key not in node_ages" 保护而无法覆盖上一次失败尝试的结果。
        # ------------------------------------------------------------------
        node_ages: Dict[str, NodeAgeEstimate] = {}
        parse_errors = []
        negative_date_annotations = 0
        for schema in ("nexus", "newick"):
            node_ages = {}
            try:
                chronogram = _DendropyTree.get(
                    data=dated_tree_newick, schema=schema, preserve_underscores=True
                )
                try:
                    if chronogram.is_rooted is None or chronogram.is_rooted is False:
                        chronogram.is_rooted = True
                except Exception:
                    pass

                # 用全名在树中定位各校准的 MRCA 节点（LSD2 输出保留全名）。
                # 根节点校准没有 mrca_leaf_pair，直接映射到 chronogram 的 seed_node。
                # 同时持有节点对象引用（而不只是 id），并以身份比对取回，避免
                # "只存 id、不存引用"时对象被回收后 id 被复用而静默贴错名字。
                mrca_cal_by_node: Dict[int, Tuple[Any, str]] = {}
                for cal in self._calibrations:
                    if not cal.name:
                        continue
                    if cal.is_root_node:
                        mrca_cal_by_node[id(chronogram.seed_node)] = (
                            chronogram.seed_node,
                            cal.name,
                        )
                        continue
                    if not cal.mrca_leaf_pair:
                        continue
                    pair = self._mapped_pair(cal.mrca_leaf_pair)
                    if pair is None:
                        continue
                    taxa = []
                    for tip_name in pair:
                        taxon = chronogram.taxon_namespace.get_taxon(tip_name)
                        if taxon is None:
                            break
                        taxa.append(taxon)
                    if len(taxa) == len(pair):
                        try:
                            mrca = chronogram.mrca(taxa=taxa)
                            if mrca is not None:
                                mrca_cal_by_node[id(mrca)] = (mrca, cal.name)
                        except Exception:
                            pass

                total_nodes = 0
                internal_idx = 1
                for node in chronogram.preorder_node_iter():
                    total_nodes += 1
                    date_val = None
                    for ann in node.annotations:
                        ann_name = str(ann.name) if ann.name is not None else ""
                        if ann_name == "date" or ann_name.endswith(":date"):
                            try:
                                date_val = float(ann.value)
                            except Exception:
                                date_val = None
                            break
                    if date_val is None:
                        continue
                    # date 为负（距今），取负得到正的节点年龄（Ma）
                    age = -date_val
                    if age < 0:
                        negative_date_annotations += 1

                    # 过滤叶节点：PhyloDater 的节点年龄表只保留内部/校准节点
                    if node.is_leaf():
                        continue

                    entry = mrca_cal_by_node.get(id(node))
                    cal_name = (
                        entry[1] if entry is not None and entry[0] is node else ""
                    )
                    node_label = node.label or ""

                    # 优先使用校准名或节点 label；未命名内部节点使用稳定序号
                    if cal_name:
                        key = cal_name
                    elif node_label:
                        key = node_label
                    else:
                        key = f"internal_node_{internal_idx}"
                        internal_idx += 1
                    if key and key not in node_ages:
                        node_ages[key] = NodeAgeEstimate(
                            mean_age=age, ci_type=CIType.NONE
                        )

                if node_ages:
                    self.logger.info(
                        f"LSD2: annotated {len(node_ages)}/{total_nodes} node ages from [&date=...]"
                    )
                    break
                else:
                    parse_errors.append(f"{schema}: no [&date=...] ages extracted")
            except Exception as e:
                parse_errors.append(f"{schema}: {e}")
                continue

        if negative_date_annotations:
            msg = (
                f"LSD2: {negative_date_annotations} node date annotation(s) were "
                "positive, so 'age = -date' produced NEGATIVE node ages. The output "
                "dates are not on the 'negative = past' axis this adapter writes "
                "(Ma relative to the present) — check the date unit of the input "
                "calibrations/tip dates. Values are kept as computed (not abs())."
            )
            self.logger.warning(msg, category=SemanticDegradationWarning)
            self._warnings.append(SemanticDegradationWarning(msg))

        # ------------------------------------------------------------------
        # 回退路径：若注解解析未能提取到任何年龄，按 MRCA 拓扑以 root-to-node
        # 距离解码 chronogram 年龄（_extract_chronogram_ages）。
        # ------------------------------------------------------------------
        if not node_ages:
            for schema in ("nexus", "newick"):
                try:
                    chronogram = _DendropyTree.get(
                        data=dated_tree_newick,
                        schema=schema,
                        preserve_underscores=True,
                    )
                    node_ages = self._extract_chronogram_ages(
                        chronogram, self._mapped_calibrations(), unit_factor=1.0
                    )
                    if node_ages:
                        break
                except Exception as e:
                    parse_errors.append(f"fallback {schema}: {e}")
                    continue

        if not node_ages:
            err_detail = "; ".join(parse_errors) if parse_errors else "unknown"
            self.logger.warning(f"Could not decode LSD2 chronogram ages ({err_detail})")

        if not node_ages:
            self.logger.warning(
                "LSD2: parsed a timetree but extracted no node ages. "
                "The chronogram may have tip-name mismatches with calibrations."
            )

        reverse_map = {
            safe: original
            for original, safe in (getattr(self, "_tip_name_map", None) or {}).items()
            if safe != original
        }
        if reverse_map:
            dated_tree_newick = replace_leaf_labels_in_newick(
                dated_tree_newick, reverse_map
            )

        result = DatingResult(
            method_name=self.method_name,
            run_id=f"{self.method_name}_{self.work_dir.name}",
            dated_tree_newick=dated_tree_newick,
            node_ages=node_ages,
            raw_output_path=self.work_dir,
            execution_seconds=self._execution_seconds,
            metadata={"execution_time": self._execution_seconds},
        )

        for warning in self._warnings:
            result.add_warning(warning)

        self.logger.success(f"Parsed LSD2 results: {len(node_ages)} node ages")
        return result
