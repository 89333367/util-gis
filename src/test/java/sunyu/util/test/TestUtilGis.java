package sunyu.util.test;

import cn.hutool.core.convert.Convert;
import cn.hutool.core.date.DateUtil;
import cn.hutool.core.date.LocalDateTimeUtil;
import cn.hutool.core.io.FileUtil;
import cn.hutool.core.io.resource.ResourceUtil;
import cn.hutool.core.util.ReUtil;
import cn.hutool.core.util.StrUtil;
import cn.hutool.json.JSONUtil;
import cn.hutool.log.Log;
import cn.hutool.log.LogFactory;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Geometry;
import org.locationtech.jts.geom.MultiPolygon;
import sunyu.util.GisUtil;
import sunyu.util.pojo.*;
import sunyu.util.test.config.MyBatis;
import sunyu.util.test.entity.DP;
import sunyu.util.test.entity.FarmWorkSplitDay;
import sunyu.util.test.mapper.farm.FarmMapper;
import sunyu.util.test.mapper.tdengine.TdengineMapper;
import sunyu.util.test.pojo.TestInfo;

import java.math.BigDecimal;
import java.time.LocalDateTime;
import java.util.*;
import java.util.stream.Collectors;

public class TestUtilGis {
    Log log = LogFactory.get();
    GisUtil gisUtil = GisUtil.builder().build();
    String path = "c:/tmp/testFiles";
    private final String DID_REG = "[a-zA-Z0-9]+[ ]?[a-zA-Z0-9]+";

    private TreeMap<String, String> parseProtocolString(String protocolString) {
        if (StrUtil.isNotBlank(protocolString)) {
            String[] data = protocolString.split("\\$");
            // 1. 消息元数据间使用一个“$”为分隔符。
            // 2. 消息结构：消息前缀;序列号;终端 ID;命令标识;参数明细。固定 5 列。
            // 3. 前缀主要有 SUBMIT 和 REPORT 两种，SUBMIT 表示主动发送，REPORT 表示应答。
            // 4. 序列号主要用于下行指令的状态通知匹配，主动上传的消息序列号默认为 1。
            // 5. 国标终端的 VIN 用于终端 ID，其它终端 ID 为博创自定义 ID。
            // 6. 参数明细包含多个参数，单个参数以 KEY:VALUE 形式，多个参数以半角逗号分隔。
            // 7. 车辆登入示例： SUBMIT$1$LVBV4J0B2AJ063987$LOGIN$TIME:20150623120000,1001:1
            if (data.length == 5 && StrUtil.isNotBlank(data[2]) && ReUtil.isMatch(DID_REG, data[2])) {
                // 如果是内部协议的5段，并且，设备编号不为空
                TreeMap<String, String> params = new TreeMap<>();
                params.put("params0", data[0]);// 前缀,SUBMIT 和REPORT 两种，SUBMIT 表示主动发送，REPORT 表示应答
                params.put("params1", data[1]);// 消息id
                params.put("params2", data[2]);// 终端编号
                params.put("params3", data[3]);// 命令标识,PACKET,LINKSTATUS,TERMIN,TERMOUT,REALTIME,HISTORY,GETARG,SETARG,CONTROL,UPDATE,NOTIFY
                params.put("did", params.get("params2"));// 冗余key，便于检索
                String[] datas = data[4].split(",");// 数据部分
                for (String kv : datas) {// 拼装内部协议key数据
                    String[] keyValue = kv.split(":");
                    if (keyValue.length == 2) {// key和value都有，例如：key:value
                        String id = keyValue[0];// 内部协议数字key
                        String value = keyValue[1];// 网关转换后的值
                        if (StrUtil.isNotBlank(id) && StrUtil.isNotBlank(value)) {
                            params.put(id, value);// 使用内部协议的数字key
                        }
                    }
                }
                return params;
            }
        }
        return null;
    }

    List<DP> selectWorkPoints(String did, LocalDateTime startTime, LocalDateTime endTime) {
        TdengineMapper mapper = MyBatis.getMapper(TdengineMapper.class);
        List<DP> l = mapper.selectWorkPoints(did, startTime, endTime, false);
        if (l.isEmpty()) {
            l = mapper.selectWorkProtocol(did, startTime, endTime, false);
            for (DP dp : l) {
                Map<String, String> protocol = parseProtocolString(dp.getProtocol());
                dp.setP3014(LocalDateTimeUtil.parse(protocol.get("3014"), "yyyyMMddHHmmss"));
                dp.setP2602(Double.parseDouble(protocol.get("2602")));
                dp.setP2603(Double.parseDouble(protocol.get("2603")));
                dp.setP3020(Convert.toInt(protocol.get("3020")));
                dp.setP4031(Convert.toInt(protocol.get("4031")));
                dp.setP2204(Convert.toDouble(protocol.get("2204")));
            }
        }
        return l;
    }

    void 测试不拆分数据(String did, String startTime, String endTime, double jobWidth) {
        List<Wgs84Point> l = getWgs84Points(did, startTime, endTime, new SplitRoadParams());
        List<String> partsInfo = new ArrayList<>();
        FarmPlot farmPlot = gisUtil.getFarmPlot(l, jobWidth);
        partsInfo.add(StrUtil.format("共有 {} 个地块", 1));
        partsInfo.add(StrUtil.format("作业总幅宽（米）: {}", farmPlot.getWorkingWidth()));
        partsInfo.add(StrUtil.format("总WKT: {}", farmPlot.getWkt()));
        partsInfo.add(StrUtil.format("作业总面积（亩）: {}", farmPlot.getMu()));
        partsInfo.add(StrUtil.format("作业总里程（米）: {}", farmPlot.getJobMileage()));
        partsInfo.add(StrUtil.format("作业时间范围: {} - {}", farmPlot.getStartTime(), farmPlot.getEndTime()));
        partsInfo.add(StrUtil.format("聚类总点数: {}", farmPlot.getClusterPointCount()));
        if (farmPlot.getCenterWgs84Point() != null) {
            partsInfo.add(StrUtil.format("中心点：经度{},纬度{}", farmPlot.getCenterWgs84Point().getLongitude(),
                    farmPlot.getCenterWgs84Point().getLatitude()));
        }
        partsInfo.add("\n");
        int partIndex = 1;
        List<String> partInfo = new ArrayList<>();
        partInfo.add(StrUtil.format("地块 {}:", partIndex++));
        if (farmPlot.getWgs84Geometry() instanceof MultiPolygon) {
            partInfo.add(StrUtil.format("包含 {} 个子地块", farmPlot.getWgs84Geometry().getNumGeometries()));
        }
        partInfo.add(StrUtil.format("作业总幅宽（米）：{}", farmPlot.getWorkingWidth()));
        partInfo.add(StrUtil.format("子WKT: {}", farmPlot.getWkt()));
        String pointsStr = farmPlot.getGeometryPoints().stream()
                .map(p -> StrUtil.format("{},{},{},{}",
                        DateUtil.format(p.getGpsTime(), "yyyyMMddHHmmss"),
                        p.getLongitude(),
                        p.getLatitude(),
                        p.getSpeed() != null ? p.getSpeed() : 0.0))
                .collect(Collectors.joining("#"));
        partInfo.add(StrUtil.format("子点位集合：{}", pointsStr));
        partInfo.add(StrUtil.format("作业面积（亩）: {}", farmPlot.getMu()));
        partInfo.add(StrUtil.format("作业里程（米）: {}", farmPlot.getJobMileage()));
        partInfo.add(StrUtil.format("作业时间范围: {} - {}", farmPlot.getStartTime(), farmPlot.getEndTime()));
        partInfo.add(StrUtil.format("聚类点数: {}", farmPlot.getClusterPointCount()));
        if (farmPlot.getCenterWgs84Point() != null) {
            partInfo.add(StrUtil.format("中心点：经度{},纬度{}", farmPlot.getCenterWgs84Point().getLongitude(),
                    farmPlot.getCenterWgs84Point().getLatitude()));
        }
        partsInfo.add(StrUtil.join("\n", partInfo) + "\n");
        String partsFile = StrUtil.format(path + "/{}_{}_{}_{}_parts.txt", did, startTime, endTime,
                farmPlot.getWorkingWidth());
        FileUtil.writeUtf8Lines(partsInfo, partsFile);

        List<Wgs84Point> fl = gisUtil.filterWgs84Points(l);
        List<GaussPoint> gaussPointList = gisUtil.toGaussPointList(fl);
        List<String> gaussXyList = new ArrayList<>();
        for (GaussPoint gaussPoint : gaussPointList) {
            gaussXyList.add(StrUtil.format("{},{}", gaussPoint.getGaussX(), gaussPoint.getGaussY()));
        }
        String fileName = path
                + StrUtil.format("/{}_{}_{}_{}_gauss.txt", did, startTime, endTime, farmPlot.getWorkingWidth());
        FileUtil.writeUtf8Lines(gaussXyList, fileName);

        String html = ResourceUtil.readUtf8Str("showGeometrysTemplate_leaflet.html");
        StringBuilder trace = new StringBuilder();
        for (Wgs84Point wgs84Point : l) {
            trace.append(
                    StrUtil.format("{},{},{},{}\n", LocalDateTimeUtil.format(wgs84Point.getGpsTime(), "yyyyMMddHHmmss"),
                            wgs84Point.getLongitude(), wgs84Point.getLatitude(), wgs84Point.getSpeed()));
        }
        html = StrUtil.replace(html, "${trace}", trace.toString());
        FileUtil.writeUtf8String(trace.toString(), path
                + StrUtil.format("/{}_{}_{}_{}_trace.txt", did, startTime, endTime, farmPlot.getWorkingWidth()));
        StringBuilder outline = new StringBuilder();
        outline.append(farmPlot.getWkt());
        outline.append("\n");
        if (StrUtil.isNotBlank(outline.toString())) {
            html = StrUtil.replace(html, "${outline}", outline.toString());
        } else {
            html = StrUtil.replace(html, "${outline}", farmPlot.getWkt());
        }
        FileUtil.writeUtf8String(html,
                path + StrUtil.format("/{}_{}_{}_{}.html", did, startTime, endTime, farmPlot.getWorkingWidth()));
    }

    void 测试拆分数据(String did, String startTime, String endTime, double jobWidth) {
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    void 测试拆分数据(String did, String startTime, String endTime, double jobWidth, SplitRoadParams splitRoadParams) {
        List<Wgs84Point> l = getWgs84Points(did, startTime, endTime, splitRoadParams);

        List<String> partsInfo = new ArrayList<>();
        SplitResult splitResult = gisUtil.splitRoad(l, jobWidth, splitRoadParams);
        partsInfo.add(StrUtil.format("共有 {} 个地块", splitResult.getFarmPlots().stream()
                .mapToInt(farmPlot -> farmPlot.getWgs84Geometry().getNumGeometries())
                .sum()));
        partsInfo.add(StrUtil.format("作业总幅宽（米）: {}", splitResult.getWorkingWidth()));
        partsInfo.add(StrUtil.format("总WKT: {}", splitResult.getWkt()));
        partsInfo.add(StrUtil.format("作业总面积（亩）: {}", splitResult.getMu()));
        partsInfo.add(StrUtil.format("作业总里程（米）: {}", splitResult.getTotalJobMileage()));
        partsInfo.add(StrUtil.format("作业时间范围: {} - {}", splitResult.getStartTime(), splitResult.getEndTime()));
        partsInfo.add(StrUtil.format("聚类总点数: {}", splitResult.getClusterPointCount()));
        if (splitResult.getCenterWgs84Point() != null) {
            partsInfo.add(StrUtil.format("中心点：经度{},纬度{}", splitResult.getCenterWgs84Point().getLongitude(),
                    splitResult.getCenterWgs84Point().getLatitude()));
        }
        partsInfo.add("\n");
        int partIndex = 1;
        for (FarmPlot farmPlot : splitResult.getFarmPlots()) {
            List<String> partInfo = new ArrayList<>();
            partInfo.add(StrUtil.format("地块 {}:", partIndex++));
            if (farmPlot.getWgs84Geometry() instanceof MultiPolygon) {
                partInfo.add(StrUtil.format("包含 {} 个子地块", farmPlot.getWgs84Geometry().getNumGeometries()));
            }
            partInfo.add(StrUtil.format("作业总幅宽（米）：{}", farmPlot.getWorkingWidth()));
            partInfo.add(StrUtil.format("子WKT: {}", farmPlot.getWkt()));
            String pointsStr = farmPlot.getGeometryPoints().stream()
                    .map(p -> StrUtil.format("{},{},{},{}",
                            DateUtil.format(p.getGpsTime(), "yyyyMMddHHmmss"),
                            p.getLongitude(),
                            p.getLatitude(),
                            p.getSpeed() != null ? p.getSpeed() : 0.0))
                    .collect(Collectors.joining("#"));
            partInfo.add(StrUtil.format("子点位集合：{}", pointsStr));
            partInfo.add(StrUtil.format("作业面积（亩）: {}", farmPlot.getMu()));
            partInfo.add(StrUtil.format("作业里程（米）: {}", farmPlot.getJobMileage()));
            partInfo.add(StrUtil.format("作业时间范围: {} - {}", farmPlot.getStartTime(), farmPlot.getEndTime()));
            partInfo.add(StrUtil.format("聚类点数: {}", farmPlot.getClusterPointCount()));
            if (farmPlot.getCenterWgs84Point() != null) {
                partInfo.add(StrUtil.format("中心点：经度{},纬度{}", farmPlot.getCenterWgs84Point().getLongitude(),
                        farmPlot.getCenterWgs84Point().getLatitude()));
            }
            partsInfo.add(StrUtil.join("\n", partInfo) + "\n");
        }
        String partsFile = StrUtil.format(path + "/{}_{}_{}_{}_parts.txt", did, startTime, endTime,
                splitResult.getWorkingWidth());
        FileUtil.writeUtf8Lines(partsInfo, partsFile);

        List<Wgs84Point> fl = gisUtil.filterWgs84Points(l);
        List<GaussPoint> gaussPointList = gisUtil.toGaussPointList(fl);
        List<String> gaussXyList = new ArrayList<>();
        for (GaussPoint gaussPoint : gaussPointList) {
            gaussXyList.add(StrUtil.format("{},{}", gaussPoint.getGaussX(), gaussPoint.getGaussY()));
        }
        String fileName = path
                + StrUtil.format("/{}_{}_{}_{}_gauss.txt", did, startTime, endTime, splitResult.getWorkingWidth());
        FileUtil.writeUtf8Lines(gaussXyList, fileName);

        String html = ResourceUtil.readUtf8Str("showGeometrysTemplate_leaflet.html");
        StringBuilder trace = new StringBuilder();
        for (Wgs84Point wgs84Point : l) {
            trace.append(
                    StrUtil.format("{},{},{},{}\n", LocalDateTimeUtil.format(wgs84Point.getGpsTime(), "yyyyMMddHHmmss"),
                            wgs84Point.getLongitude(), wgs84Point.getLatitude(), wgs84Point.getSpeed()));
        }
        html = StrUtil.replace(html, "${trace}", trace.toString());
        FileUtil.writeUtf8String(trace.toString(), path
                + StrUtil.format("/{}_{}_{}_{}_trace.txt", did, startTime, endTime, splitResult.getWorkingWidth()));
        StringBuilder outline = new StringBuilder();
        for (FarmPlot farmPlot : splitResult.getFarmPlots()) {
            outline.append(farmPlot.getWkt());
            outline.append("\n");
        }
        if (StrUtil.isNotBlank(outline.toString())) {
            html = StrUtil.replace(html, "${outline}", outline.toString());
        } else {
            html = StrUtil.replace(html, "${outline}", splitResult.getWkt());
        }
        FileUtil.writeUtf8String(html,
                path + StrUtil.format("/{}_{}_{}_{}.html", did, startTime, endTime, splitResult.getWorkingWidth()));
    }

    private List<Wgs84Point> getWgs84Points(String did, String startTime, String endTime,
                                            SplitRoadParams splitRoadParams) {
        List<DP> dps = selectWorkPoints(did, LocalDateTimeUtil.parse(startTime, "yyyyMMddHHmmss"),
                LocalDateTimeUtil.parse(endTime, "yyyyMMddHHmmss"));
        List<Wgs84Point> l = new ArrayList<>();
        for (DP dp : dps) {
            Wgs84Point wgs84Point = new Wgs84Point();
            wgs84Point.setGpsTime(dp.getP3014());
            wgs84Point.setLongitude(dp.getP2602());
            wgs84Point.setLatitude(dp.getP2603());
            if (dp.getP3020() != null) {
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP3020() == 1) {// 终端ACC状态,0关闭，1开启
                    wgs84Point.setJobStatus(1);
                }
            }
            if (splitRoadParams.getCheckWorkingStatus() && dp.getP4031() != null) {// 作业标识,1作业,0非作业,2暂停
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP4031() == 1) {
                    wgs84Point.setJobStatus(1);// 作业标识是1，认为是作业
                }
            }
            if (dp.getP2204() != null) {
                wgs84Point.setSpeed(dp.getP2204());
            }
            l.add(wgs84Point);
        }
        return l;
    }

    @Test
    void 测试地块再拆分避免时间交叉() {
        String day = "20260101";
        List<List<Wgs84Point>> ll = new ArrayList<>();
        List<Wgs84Point> l1 = new ArrayList<>();
        List<Wgs84Point> l2 = new ArrayList<>();
        List<Wgs84Point> l3 = new ArrayList<>();
        LocalDateTime startTime = LocalDateTimeUtil.parse(day + "000000", "yyyyMMddHHmmss");
        for (int i = 0; i < 86400; i++) {
            LocalDateTime t = startTime.plusSeconds(i);
            if (t.isAfter(LocalDateTimeUtil.parse(day + "080000", "yyyyMMddHHmmss"))
                    && t.isBefore(LocalDateTimeUtil.parse(day + "090000", "yyyyMMddHHmmss"))) {
                log.info("{}", t);
                Wgs84Point wgs84Point = new Wgs84Point();
                wgs84Point.setGpsTime(t);
                l1.add(wgs84Point);
            } else if (t.isAfter(LocalDateTimeUtil.parse(day + "100000", "yyyyMMddHHmmss"))
                    && t.isBefore(LocalDateTimeUtil.parse(day + "110000", "yyyyMMddHHmmss"))) {
                log.info("{}", t);
                Wgs84Point wgs84Point = new Wgs84Point();
                wgs84Point.setGpsTime(t);
                l2.add(wgs84Point);
            } else if (t.isAfter(LocalDateTimeUtil.parse(day + "120000", "yyyyMMddHHmmss"))
                    && t.isBefore(LocalDateTimeUtil.parse(day + "130000", "yyyyMMddHHmmss"))) {
                log.info("{}", t);
                Wgs84Point wgs84Point = new Wgs84Point();
                wgs84Point.setGpsTime(t);
                l3.add(wgs84Point);
            } else if (t.isAfter(LocalDateTimeUtil.parse(day + "140000", "yyyyMMddHHmmss"))
                    && t.isBefore(LocalDateTimeUtil.parse(day + "150000", "yyyyMMddHHmmss"))) {
                log.info("{}", t);
                Wgs84Point wgs84Point = new Wgs84Point();
                wgs84Point.setGpsTime(t);
                l2.add(wgs84Point);
            } else if (t.isAfter(LocalDateTimeUtil.parse(day + "160000", "yyyyMMddHHmmss"))
                    && t.isBefore(LocalDateTimeUtil.parse(day + "170000", "yyyyMMddHHmmss"))) {
                log.info("{}", t);
                Wgs84Point wgs84Point = new Wgs84Point();
                wgs84Point.setGpsTime(t);
                l1.add(wgs84Point);
            }
        }
        // 填充
        ll.add(l1);
        ll.add(l2);
        ll.add(l3);
        // 打印范围
        for (List<Wgs84Point> l : ll) {
            log.info("{} {}", l.get(0).getGpsTime(), l.get(l.size() - 1).getGpsTime());
        }
        // 再拆分 - 解决列表之间的时间交叉问题，直接在ll上修改
        ll = splitTimeOverlaps(ll);

        // 打印ll的范围
        log.info("========== 拆分后 ==========");
        for (List<Wgs84Point> l : ll) {
            log.info("{} {}", l.get(0).getGpsTime(), l.get(l.size() - 1).getGpsTime());
        }

    }

    private List<List<Wgs84Point>> splitTimeOverlaps(List<List<Wgs84Point>> wgs84Points) {
        while (true) {
            // 按开始时间排序
            wgs84Points.sort(Comparator.comparing(l -> l.get(0).getGpsTime()));

            boolean foundOverlap = false;
            List<List<Wgs84Point>> newLl = new ArrayList<>();

            for (int i = 0; i < wgs84Points.size(); i++) {
                List<Wgs84Point> current = wgs84Points.get(i);
                LocalDateTime currentEnd = current.get(current.size() - 1).getGpsTime();

                // 检查是否还有下一个列表
                if (i < wgs84Points.size() - 1) {
                    List<Wgs84Point> next = wgs84Points.get(i + 1);
                    LocalDateTime nextStart = next.get(0).getGpsTime();

                    // 如果当前段的结束时间比下一段的开始时间晚，需要拆分
                    if (currentEnd.isAfter(nextStart)) {
                        foundOverlap = true;
                        // 拆分当前段：保留从开始到nextStart-1秒的部分
                        LocalDateTime splitEnd = nextStart.minusSeconds(1);

                        List<Wgs84Point> firstPart = new ArrayList<>();
                        List<Wgs84Point> secondPart = new ArrayList<>();

                        for (Wgs84Point p : current) {
                            if (!p.getGpsTime().isAfter(splitEnd)) {
                                firstPart.add(p);
                            } else {
                                secondPart.add(p);
                            }
                        }

                        // 添加第一段（如果不为空）
                        if (!firstPart.isEmpty()) {
                            newLl.add(firstPart);
                        }
                        // 第二段留在原位置，下次循环处理
                        if (!secondPart.isEmpty()) {
                            // 将剩余的段加回去，但需要在处理完当前后再继续
                            wgs84Points.set(i, secondPart);
                            // 把剩下的所有列表（包括修改后的当前列表）添加到newLl
                            for (int j = i; j < wgs84Points.size(); j++) {
                                newLl.add(wgs84Points.get(j));
                            }
                            break; // 跳出循环，重新排序处理
                        }
                    } else {
                        newLl.add(current);
                    }
                } else {
                    newLl.add(current);
                }
            }

            wgs84Points = newLl;

            // 如果没有发现交叉，结束循环
            if (!foundOverlap) {
                break;
            }
        }
        return wgs84Points;
    }

    @Test
    void 测试获取wgs84wkt内的点位信息() {
        String did = "EC73BD2512030058";
        String yyyyMMdd = "20260403";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth);
        List<Wgs84Point> l = getWgs84Points(did, startTime, endTime, new SplitRoadParams());
        SplitResult r = gisUtil.splitRoad(l, jobWidth);
        List<GaussPoint> gl = gisUtil.getContainsWgs84GeometryPoints(r.getWkt(), l);
        List<String> trace = new ArrayList<>();
        for (Wgs84Point wgs84Point : gl) {
            trace.add(StrUtil.format("{},{},{}", LocalDateTimeUtil.format(wgs84Point.getGpsTime(), "yyyyMMddHHmmss"),
                    wgs84Point.getLongitude(), wgs84Point.getLatitude()));
        }
        FileUtil.writeUtf8Lines(trace, path + "/" + did + "_trace2.txt");
    }

    @Test
    void 测试getContainsWgs84GeometryPoints() {
        String did = "EC73BD2509060508";
        String startTime = "20260103082542";
        String endTime = "20260103165601";
        List<Wgs84Point> l = getWgs84Points(did, startTime, endTime, new SplitRoadParams());
        List<GaussPoint> gl = gisUtil.getContainsWgs84GeometryPoints(FileUtil.readUtf8String("c:/tmp/wkt.txt"), l);
        for (Wgs84Point wgs84Point : gl) {
            log.info(StrUtil.format("{},{},{}", LocalDateTimeUtil.format(wgs84Point.getGpsTime(), "yyyyMMddHHmmss"),
                    wgs84Point.getLongitude(), wgs84Point.getLatitude()));
        }
    }

    @Test
    void 测试合并WKT() {
        String wkt1 = "POLYGON ((113.19959061849814 28.841451493780283, 113.19958841430378 28.841454523727982, 113.19958693712579 28.841457878649546, 113.19958624576452 28.84146142499938, 113.19958636774035 28.841465021611832, 113.19958729819798 28.84146852532049, 113.19958900009988 28.84147179665707, 113.19959140570023 28.84147470540303, 113.19959441924213 28.841477135773104, 113.19959792076861 28.84147899102418, 113.19960177089838 28.841480197306268, 113.1996058163734 28.84148070660225, 113.19960989615987 28.8414804986391, 113.1996138478581 28.841479581695, 113.19961821207573 28.84147814584156, 113.19962173153675 28.84147748584983, 113.19962554567714 28.841477049624174, 113.1996288777483 28.84147641669514, 113.19963065679346 28.841475939371104, 113.19963283712688 28.841475233108817, 113.19963650910078 28.841473830713216, 113.19964080876954 28.841472719881494, 113.19964461048237 28.841472392824343, 113.19964841462652 28.841472697175533, 113.19965208712625 28.841473622208348, 113.19965567243378 28.84147521244738, 113.19965979356124 28.841477890447923, 113.1996608024772 28.841478505824107, 113.19966317552078 28.841479862436945, 113.19966504570485 28.841480812133664, 113.19966714520622 28.841481752112156, 113.19967120618644 28.841484156621025, 113.19967797008118 28.84149016126987, 113.19967900392272 28.841491017572295, 113.19968741141139 28.841497512791122, 113.19969549395397 28.84150327893659, 113.19969810641074 28.84150553206601, 113.19971107857886 28.84151861302458, 113.19971548714466 28.84152371110779, 113.19972170394425 28.841532988120214, 113.19972648631031 28.841539468080402, 113.19972774884735 28.841541462198922, 113.19973051465013 28.84154655442248, 113.1997317354809 28.841549426278533, 113.19973970150158 28.8415730136342, 113.19974056354869 28.84157509054311, 113.19974086306213 28.841575694458694, 113.19974162457663 28.841577068060076, 113.19975140249014 28.841592959252118, 113.19975319613671 28.841595386310264, 113.19976852231758 28.841612873524234, 113.19976953145643 28.841613937731886, 113.19977740525208 28.841621620593553, 113.19977909814304 28.84162309101243, 113.19978601102221 28.841628434982397, 113.19978787238892 28.84162971441522, 113.19979862039675 28.841636260702032, 113.19979960292868 28.84163682323551, 113.19981068330405 28.841642777101743, 113.19981193551307 28.841643397955185, 113.19983082835915 28.84165201098733, 113.19985035225459 28.841663110415876, 113.19985148325812 28.84166370885184, 113.1998622189897 28.84166898257293, 113.19986382426434 28.841669691744045, 113.19988187800384 28.84167681306488, 113.19988436946703 28.841677629388258, 113.1998849240116 28.84167777578907, 113.19988697024199 28.841678216426462, 113.19989559870804 28.84167966506387, 113.19989887679813 28.84167997754342, 113.1998999903117 28.84168000428405, 113.19990253888011 28.84167992566092, 113.19991263979713 28.841679057438164, 113.19991548248657 28.84167863358087, 113.19991653323099 28.841678408951644, 113.19991837733161 28.841677933040476, 113.199927917683 28.841675036591994, 113.1999304436296 28.841674447649908, 113.1999396181574 28.841672895401448, 113.19994986398432 28.841671726140774, 113.19995290654369 28.841671169633184, 113.19996168341468 28.841668941151934, 113.19996389042268 28.841668258376, 113.19997208948753 28.841665248453634, 113.19997628646817 28.841664167930546, 113.19998252624863 28.841663067988794, 113.19998578060601 28.841662242918122, 113.19999459297543 28.84165929467285, 113.19999873954737 28.84165825770197, 113.2000073195934 28.84165672959059, 113.20000950965006 28.841656227224846, 113.20002009122041 28.841653241432176, 113.20002181666887 28.8416526781314, 113.20003231681014 28.841648769289975, 113.2000337363385 28.841648183497277, 113.20004045133778 28.841645131224755, 113.2000434040357 28.841643494637385, 113.20004612652104 28.84164168327536, 113.20004934415896 28.841639016421635, 113.20005577877733 28.841632391928925, 113.20005782713466 28.84162987393577, 113.20005852082318 28.84162884471584, 113.20005965275409 28.841626907436353, 113.20006247541463 28.841621262113826, 113.20006351623628 28.84161865499811, 113.20006431220646 28.841616034501534, 113.20006496193729 28.84161257921124, 113.20006557520351 28.841604510935888, 113.20006553773433 28.841601682885788, 113.20006542571983 28.84160059188999, 113.20006513468725 28.84159878398725, 113.20006317522511 28.84158988252341, 113.20006283946329 28.84158635077405, 113.20006296662082 28.841579264363247, 113.2000635867222 28.841574143247694, 113.20006473715188 28.84156977731496, 113.20006726508758 28.841563237475427, 113.20006772068496 28.841561888374265, 113.20007055906943 28.841552100363852, 113.20007078963984 28.841551212243367, 113.20007209164133 28.84154554138858, 113.20007400765014 28.84154075757624, 113.20008019099984 28.841530372508227, 113.20009152749303 28.841515060852533, 113.20009740191975 28.841508214343406, 113.20011254903567 28.841493830801436, 113.20012001967393 28.841487226365594, 113.20012139430476 28.841485882628422, 113.2001265066162 28.841480350936283, 113.20012974766335 28.841477665731098, 113.20013300774367 28.841475846166418, 113.2001365994674 28.84147460151573, 113.20014087509976 28.841473897265374, 113.20014205256511 28.841473853261796, 113.2001462755155 28.841473303412805, 113.2001502773112 28.841471994794233, 113.20015388413152 28.841469984246867, 113.20015693931188 28.841467359100196, 113.2001593101483 28.841464233379245, 113.2001613280551 28.841460857104472, 113.20016284753088 28.841457561732913, 113.20016360297815 28.84145406788757, 113.20016387849641 28.841451360542806, 113.20016479573482 28.841447940179446, 113.20016624035063 28.84144501424303, 113.20016867808704 28.84144179656741, 113.20016896497813 28.841441491586338, 113.20017175165457 28.841439141539986, 113.20017327530171 28.841438132724914, 113.20017505747907 28.841437186311804, 113.20017693988616 28.841436404681904, 113.20017890293546 28.84143579596853, 113.20018092620064 28.84143536650547, 113.20018298862928 28.841435120761407, 113.20018469267441 28.841435072045208, 113.20019136321983 28.841435698155212, 113.20019368209246 28.84143579929565, 113.20019584834834 28.841435785544974, 113.20019951021172 28.841435471347026, 113.20020536054226 28.841434496291907, 113.20020922871937 28.841433496054943, 113.20021168758484 28.84143262071403, 113.200216779202 28.841430002036393, 113.20022542249298 28.84142392427526, 113.20024148184463 28.84141195554316, 113.20025013714569 28.841406328542625, 113.20025553563532 28.841403418078908, 113.20025755068336 28.84140254036084, 113.20025952841283 28.84140189298631, 113.20026157150697 28.841401428938283, 113.20026365811026 28.84140115318081, 113.20026576590188 28.841401068663735, 113.20026769572024 28.8414011672671, 113.2002727500279 28.841401970910592, 113.20027661785518 28.84140225685521, 113.2002804775008 28.841401895221914, 113.2002841903681 28.841400898996667, 113.20028762313086 28.84139930395314, 113.20029065252137 28.841397167368033, 113.20029788046054 28.841390993182518, 113.20030013591706 28.841388713457775, 113.20030192715592 28.841386134018606, 113.20030320383657 28.84138332735704, 113.20030483911016 28.84137862328158, 113.20030563625627 28.841377067292573, 113.20030672454341 28.841375429782335, 113.20030800295517 28.84137390249747, 113.2003094572234 28.841372502483804, 113.20031076970116 28.841371480149622, 113.20033563398707 28.841357154111634, 113.20035229979085 28.841347891481924, 113.20037022705924 28.841339385018134, 113.20038887177402 28.841330023088812, 113.20039081977028 28.841328911639277, 113.20039887177478 28.841323724341486, 113.20040794280942 28.841318978068212, 113.20040978616433 28.841317890458136, 113.20042151684898 28.841310126649482, 113.2004369981514 28.8413019466583, 113.20043898261325 28.84130075335562, 113.20044748358382 28.84129496957724, 113.20044968430625 28.841293235352182, 113.20044972444343 28.841293198804212, 113.20045202708506 28.84129068637544, 113.20045378408386 28.841287852722466, 113.20045392809902 28.841287561051182, 113.20045506031701 28.841284581605496, 113.20045681704866 28.841278140252943, 113.2004573768848 28.841273480089015, 113.2004573350076 28.84127199983317, 113.200456432081 28.841267135100296, 113.20045348277472 28.84125871283388, 113.20045208901789 28.841255718224353, 113.20045010985034 28.841252991156935, 113.20044667343801 28.84124908011935, 113.2004448440314 28.841246472552548, 113.20044416349667 28.84124556494068, 113.20043914514902 28.841239292007014, 113.20043657200799 28.84123665697613, 113.20043468421785 28.84123506400226, 113.20043010771731 28.84123215147359, 113.20042112219734 28.84122795609275, 113.20041872136828 28.841226612338307, 113.20041263442161 28.841222634926325, 113.20040931455975 28.841219900769794, 113.20040487141647 28.841215517610994, 113.20040406928447 28.84121477032666, 113.2003951628631 28.841206933027042, 113.20039420582222 28.84120614315537, 113.20038507201366 28.84119908819284, 113.20037634547516 28.8411927787251, 113.20037479028588 28.841191512258096, 113.20036634985489 28.841183928387856, 113.200355113743 28.84117269227678, 113.20035441282337 28.84117202596219, 113.20034441481339 28.841162989037556, 113.20033696221697 28.841155441544185, 113.20033165365419 28.841149419483063, 113.20033005737547 28.841147814458648, 113.20031378026104 28.841133280725273, 113.20030598525346 28.841125665662044, 113.20030351517937 28.84112362151675, 113.20029383563084 28.84111684740888, 113.20028563806555 28.841110387687735, 113.20024627492431 28.841075665327036, 113.2002382413569 28.84106685650288, 113.20023757159154 28.841066159042317, 113.20022972591 28.841058396467087, 113.2002288541718 28.841057585929853, 113.20021390294787 28.841044519215227, 113.20020588966052 28.841037910813597, 113.20020271132796 28.84103453839631, 113.20019891959801 28.84102959120766, 113.20019825804633 28.841028777677934, 113.20019161960285 28.8410210749267, 113.20018710817152 28.841015169743233, 113.20018478570015 28.84101265228177, 113.20017658674287 28.841005240527068, 113.20017377030364 28.841003117881286, 113.20016347287223 28.840996681619252, 113.20014636388376 28.840984918083564, 113.20014373980486 28.84098264796404, 113.20013936947643 28.840977570571322, 113.20013688160665 28.840975165867597, 113.20013394361813 28.84097319376644, 113.20013065108795 28.840971718423223, 113.20012711112707 28.840970787833108, 113.2001231272346 28.84097007738361, 113.2001184278803 28.840968754510655, 113.2001149132776 28.840967033417133, 113.20011185217415 28.840964736883844, 113.20010936433545 28.8409619547625, 113.20010754709902 28.840958795904367, 113.2001063348695 28.840954950252726, 113.20010617792077 28.84095382447389, 113.20010533154885 28.840950458291534, 113.20010377314141 28.84094729542821, 113.20010155965048 28.840944451470964, 113.20009877196838 28.84094203035237, 113.20009551197117 28.840940120552336, 113.20009189879548 28.840938791864634, 113.20008806448519 28.84093809284619, 113.20008414916525 28.840938049042695, 113.20008029592128 28.840938662054963, 113.20007664557022 28.84093990948042, 113.20007333151439 28.840941745731836, 113.20007047486621 28.840944103703325, 113.20006781612726 28.840946762441362, 113.20006676942793 28.840947898963616, 113.20005615402617 28.84096043232659, 113.20004790405949 28.84096883425735, 113.20004691995392 28.840969918114652, 113.20003908768665 28.840979259648453, 113.20002593918744 28.840991670375345, 113.20001295999288 28.841004760367003, 113.200012061692 28.84100573376165, 113.2000011940701 28.841018384490873, 113.19997837854507 28.841041200013343, 113.1999656166013 28.841052983484104, 113.19995369237967 28.84106490450297, 113.19994360649301 28.8410757684145, 113.19994121174851 28.841077911430965, 113.19993030344834 28.84108649216251, 113.19992841537986 28.84108818687961, 113.19991903336442 28.841097799325848, 113.19991744589481 28.84109965543301, 113.19990909846899 28.841110849437992, 113.19990196656434 28.84112142124509, 113.19990032157247 28.84112348447133, 113.19989422246356 28.841130229279884, 113.19988352072365 28.841140080320756, 113.19987335906292 28.84115017885421, 113.19986225380497 28.841160445311292, 113.19986112812823 28.841161576930666, 113.19985183317607 28.841171747265083, 113.1998416354739 28.841182020409708, 113.1998228190138 28.8412027185133, 113.19981194123021 28.841215636889686, 113.19979442902576 28.841233136296637, 113.19977184331128 28.84125476611178, 113.19975080849868 28.8412767570497, 113.19972914006851 28.84129845720029, 113.19970688676534 28.841321821807405, 113.19970609854856 28.84132270372598, 113.19968627511001 28.841346362923225, 113.1996659478237 28.841367675528613, 113.1996455423828 28.841390024342246, 113.1996331671526 28.84140422783689, 113.19962247044243 28.841414204089777, 113.19962133278298 28.841415359567, 113.19960378283868 28.841434791248485, 113.19960275240517 28.841436038078523, 113.1995935682389 28.84144821290393, 113.19959061849814 28.841451493780283), (113.19999616621556 28.841203746035074, 113.19999412479692 28.841201337414525, 113.1999921736482 28.84119805213349, 113.19999106100266 28.841194777547308, 113.19999067509005 28.841191376486904, 113.19999102996402 28.841187972806065, 113.1999921127011 28.84118469045683, 113.19999388387143 28.841181648970874, 113.19999683859898 28.841178330613317, 113.19999685644643 28.841178314340954, 113.1999992121419 28.84117662984208, 113.20000290097157 28.84117476514123, 113.20000661327175 28.84117365261404, 113.20001049905059 28.841173188030126, 113.20001441386394 28.84117338865924, 113.20001821218804 28.841174247043472, 113.20002175282957 28.84117573127452, 113.20002549701685 28.841178172756422, 113.20002663135678 28.841179120079754, 113.2000330614598 28.84118544824394, 113.20003435381702 28.841186610141122, 113.20004517406561 28.84119549850259, 113.20005989801419 28.841209076731325, 113.20006109251894 28.841210092458393, 113.20006727603608 28.84121493970597, 113.20007710848199 28.841224382289447, 113.200108676397 28.841252092912875, 113.20011382357066 28.841257166669287, 113.20011589115639 28.841258936482912, 113.20012888799987 28.841268591643672, 113.20017412249148 28.84130863701285, 113.20018204114466 28.841316418080417, 113.20018344491483 28.841317668986292, 113.20019111847024 28.84132387075767, 113.20019338196532 28.841326074696152, 113.20019519361824 28.84132818867606, 113.2001976076595 28.84133188297028, 113.20019874592482 28.841334510946, 113.20019910683901 28.84133567137267, 113.20019971211585 28.84133830686291, 113.20020041726035 28.84134329291224, 113.20020049866488 28.841345240491158, 113.20020036529002 28.841347056766722, 113.20020002388574 28.841348851840404, 113.20019947795622 28.84135060728642, 113.20019873310464 28.84135230508846, 113.20019779697567 28.841353927821082, 113.20019667917768 28.84135545882842, 113.20019539118337 28.841356882396987, 113.20019394621194 28.841358183916007, 113.20019235909434 28.841359350026917, 113.20019064612032 28.841360368761077, 113.20018882487084 28.8413612296628, 113.20018691403898 28.84136192389587, 113.20018493323664 28.84136244433502, 113.20018290279423 28.841362785638616, 113.20018084355137 28.84136294430363, 113.20017877664354 28.841362918701574, 113.20017672328468 28.841362709095225, 113.20017470454982 28.841362317635912, 113.20017274115862 28.84136174834143, 113.20017085326269 28.841361007054893, 113.200169210868 28.84136017746858, 113.20016597368232 28.841358059318356, 113.20016473658073 28.84135707669768, 113.20015781721817 28.841350442416353, 113.20015651023878 28.841349297312338, 113.20014857778838 28.84134294671666, 113.20013410378797 28.84132868302474, 113.20013334896721 28.841327978221358, 113.2001255286876 28.841321058302125, 113.20012470485828 28.841320368694518, 113.2001147304045 28.841312471512975, 113.20010964151983 28.841307945671964, 113.20010741527183 28.84130557673516, 113.20010266536912 28.841299740693156, 113.20010034622474 28.84129735955473, 113.20009923836537 28.84129640445742, 113.20009748706565 28.841295057317218, 113.20009260476911 28.84129171232389, 113.20008965388537 28.841289240365917, 113.20008473892948 28.84128440468902, 113.20008387430241 28.841283604708682, 113.20005996279095 28.841262795693257, 113.2000589959598 28.841262006814464, 113.2000538522538 28.841258073007673, 113.2000513643487 28.84125579406397, 113.2000399186988 28.841243694337965, 113.20003799852455 28.84124192402479, 113.20003728994043 28.841241353798345, 113.20003600524333 28.84124040203159, 113.20002774193655 28.841234772894058, 113.20002184861475 28.84123012166192, 113.20001949853368 28.841227905516604, 113.2000097176587 28.841217330486135, 113.19999616621556 28.841203746035074))";
        String wkt2 = "POLYGON ((113.19865474539174 28.840382152993836, 113.19865250779044 28.840385044867464, 113.19865094655249 28.840388262773693, 113.19865012045224 28.840391685571493, 113.198650060589 28.84039518440647, 113.19865076921651 28.840398627561722, 113.19865221965784 28.84040188541646, 113.19865435730993 28.84040483532569, 113.19865710169874 28.84040736623733, 113.19866034950938 28.840409382872803, 113.19866397847494 28.840410809313994, 113.19866785197948 28.84041159186117, 113.1986718242014 28.840411701054585, 113.1986757456025 28.840411132783576, 113.19867946855807 28.840409908441245, 113.1986833225303 28.84040824986629, 113.19868735271653 28.840407260348233, 113.19869136514747 28.84040699939796, 113.19869535737487 28.84040743925647, 113.19869917306171 28.840408562698737, 113.19870266278552 28.840410325730762, 113.19870568988692 28.84041265931127, 113.19870813582455 28.8404154720572, 113.19870995783904 28.84041874919201, 113.19871118937456 28.840422687263494, 113.19871265529027 28.84042603230299, 113.19871484376385 28.840429055905506, 113.19871766829958 28.840431638567974, 113.19872101726202 28.840433678214783, 113.19872475828896 28.84043509423214, 113.19872874352215 28.84043583065424, 113.19873181092997 28.84043612156782, 113.19873604941786 28.840437116245152, 113.19873960268613 28.84043864815584, 113.19874275184412 28.840440756850708, 113.1987453777039 28.84044336252089, 113.19874738088265 28.840446366547738, 113.19874880075663 28.840449945598127, 113.19874933159697 28.84045258847206, 113.19875037999729 28.84045591297408, 113.1987521282371 28.84045900084536, 113.19875451233055 28.8404617390696, 113.19875744501981 28.84046402742751, 113.19876081896813 28.840465782165044, 113.19876451068882 28.840466939058636, 113.19876838506441 28.840467455765864, 113.19877230029263 28.84046731337523, 113.19877611307557 28.840466517098243, 113.19877968386521 28.8404650960787, 113.1987828819702 28.840463102326055, 113.19878559033971 28.840460608811842, 113.19879070301323 28.84045489500206, 113.19879832396849 28.840447972141792, 113.19879927403353 28.840447047147357, 113.19880669838264 28.840439296026176, 113.1988100489895 28.84043664305433, 113.19881342265701 28.840434867132085, 113.19881712129558 28.84043369577042, 113.19882111981741 28.84043315749998, 113.19882568038595 28.840433281141156, 113.19882946541163 28.840433074498215, 113.19883314229793 28.84043225700793, 113.19883658500369 28.840430856693324, 113.19883967551533 28.84042892155619, 113.19884230789226 28.84042651793174, 113.19884439189846 28.84042372821454, 113.19884585609563 28.840420648034183, 113.19884751173996 28.840415996295974, 113.19884930347091 28.840412390523053, 113.19885263682195 28.84040724822118, 113.19885655664908 28.84040208634036, 113.19885826908225 28.840400160775655, 113.19886610325501 28.84039249444043, 113.1988766466838 28.84038368832576, 113.19887833408796 28.84038252629437, 113.19888009042259 28.840381552501576, 113.19888195002986 28.840380740858603, 113.19888389366537 28.84038009976482, 113.19888590121627 28.84037963585435, 113.1988879519074 28.84037935392795, 113.19889002451757 28.840379256903077, 113.19889209759896 28.840379345783766, 113.19889414969839 28.840379619650236, 113.19889615958029 28.840380075668463, 113.19889810644563 28.840380709119447, 113.19889981356987 28.84038144587281, 113.19890319989288 28.840383375924038, 113.1989087913969 28.840387286844383, 113.19891040251329 28.840388641869392, 113.19891176653375 28.84039005309399, 113.19891295817013 28.840391580544576, 113.19891388015421 28.840393071206506, 113.1989154369986 28.84039652066415, 113.19891916319952 28.840407425010913, 113.19891957184325 28.840408497689193, 113.19892587051243 28.84042345780275, 113.19892730571806 28.840426157789686, 113.19892912061093 28.840428945573272, 113.19893166723656 28.840432042402288, 113.19893712738819 28.84043738340446, 113.19893922088394 28.840439159665905, 113.19894275190066 28.840441756376425, 113.19894577748558 28.840444616701102, 113.19894780539634 28.84044744692588, 113.19894911574886 28.840450371395146, 113.19895026300676 28.84045638310968, 113.19895129302017 28.84045974824449, 113.19895303891128 28.840462876103597, 113.19895543548036 28.84046564987799, 113.19895839322847 28.840467965981905, 113.1989618016992 28.840469737921126, 113.19896553360438 28.84047089952309, 113.198969449577 28.840471407408113, 113.19897340337619 28.840471242609382, 113.19897724734851 28.840470411281252, 113.19898083794193 28.840468944469464, 113.19898331556128 28.84046766281912, 113.19898944684245 28.84046505177445, 113.19899255903962 28.840464017854273, 113.19899670077507 28.840463275240825, 113.19900059741457 28.84046324429239, 113.19900442925211 28.840463868176546, 113.19900805565631 28.840465123996232, 113.19901178166305 28.840467211073797, 113.19904052583668 28.84048888172306, 113.19906430097092 28.84050769228182, 113.19907367296271 28.840514684779855, 113.19908318091716 28.84052112742493, 113.19910475457482 28.8405373364161, 113.1991188266617 28.840549946822335, 113.19912077126291 28.840551480429717, 113.19914502134154 28.84056828083841, 113.19916753267803 28.840584869131845, 113.19916888286802 28.840585782794275, 113.19917403517636 28.84058897839836, 113.199203651212 28.84061131069631, 113.19921715719815 28.840621045333044, 113.19923977200447 28.8406363498576, 113.1992628695847 28.840653598751903, 113.19926777874349 28.840657875585862, 113.19927031216982 28.840660675530835, 113.19927280664186 28.84066453933772, 113.19927514008175 28.840667443676445, 113.19927807562381 28.84066988819385, 113.19928149903954 28.840671777768275, 113.19928527711623 28.84067303887216, 113.1992885296397 28.840673811665745, 113.19929265175573 28.84067539595547, 113.19929592967551 28.84067740605353, 113.19929869802995 28.840679941616436, 113.19930091202293 28.840682990220746, 113.199302650369 28.840686786027355, 113.19930452733068 28.840689943127334, 113.1993070726629 28.840692713649062, 113.19931018699204 28.84069498942708, 113.19931374872998 28.8406966816115, 113.19931761882087 28.840697724136838, 113.19932043189887 28.840698220927028, 113.19932492762581 28.84069856838829, 113.19932940064535 28.840698040544655, 113.19933363380724 28.840696663021166, 113.19933742160588 28.840694502692, 113.19934762644019 28.840687159300245, 113.1993497034621 28.840685438957134, 113.19935786033042 28.840677671842947, 113.19936103163982 28.840675333174914, 113.19936417086191 28.840673752849288, 113.19936780323853 28.840672615926724, 113.19937211700781 28.840671897703544, 113.19937609353116 28.84067085931075, 113.19937975093893 28.8406691368416, 113.19938293925658 28.84066680092718, 113.19938552774482 28.84066394735332, 113.19939227540584 28.840654729440242, 113.19939531319606 28.840651647064835, 113.19939867890406 28.84064936245017, 113.1994038577042 28.840647004753077, 113.19940693884348 28.840645279418695, 113.19940962309224 28.8406430997915, 113.19941182514438 28.840640535140565, 113.19941695520964 28.840633299610793, 113.19941855460387 28.840631436629625, 113.19942009953586 28.840630016118322, 113.19942362507551 28.840627520701993, 113.19942781232137 28.840625015602715, 113.19943073889327 28.840622890839153, 113.19943480825444 28.840619330147785, 113.19943811088501 28.840615551870062, 113.19943900212492 28.840614192015334, 113.19944097099665 28.8406100860934, 113.19944375858707 28.840601407831983, 113.1994458931352 28.840597051065952, 113.19944713347218 28.840593604592964, 113.19944756816888 28.840590009542847, 113.19944717975629 28.840586410387296, 113.1994459838435 28.84058295176297, 113.19944469823638 28.84058024380054, 113.19944364561267 28.840576497001297, 113.19944345717212 28.84057301746942, 113.19944403743696 28.84056957165563, 113.19944536444667 28.840566289970546, 113.19944773606379 28.84056278170104, 113.1994497928196 28.840560475732126, 113.19945193642269 28.84055848894995, 113.19945562715155 28.840555979555724, 113.19946047478786 28.840553467251297, 113.19946226467925 28.84055242477056, 113.1994682097459 28.84054855326032, 113.19947225807462 28.840546603182638, 113.19947648904817 28.840545434539276, 113.19948093721351 28.840544841593918, 113.19948468971855 28.840544016168774, 113.19948819908626 28.84054258432665, 113.19949134017818 28.840540597124797, 113.1994940009878 28.840538125423716, 113.19949824238581 28.840533353850233, 113.19950093912435 28.84052934265837, 113.1995016277735 28.840527927845873, 113.1995030668683 28.84052344207095, 113.19950420505344 28.840516612954588, 113.19950439511169 28.84051306881598, 113.19950425833103 28.84051072523856, 113.19950312211341 28.840505659679113, 113.19950094881762 28.840500226441044, 113.1994998733343 28.840498019174202, 113.1994997099054 28.840497737223405, 113.19949771829761 28.84049495940299, 113.1994951874683 28.84049254575243, 113.19949504152332 28.8404924298027, 113.19949196387367 28.8404904110746, 113.19948219906932 28.840485181639846, 113.19948089399927 28.840484538973786, 113.19946652725402 28.84047805867292, 113.19946312992865 28.840476078973314, 113.1994619849557 28.840475268546765, 113.19945178920759 28.840466643145938, 113.19945097495176 28.84046599044307, 113.19944570081832 28.84046198563704, 113.19943730085348 28.84045411678983, 113.1994357614544 28.840452817437768, 113.19941262915874 28.84043523268907, 113.19939726254728 28.840422773134343, 113.19938700860426 28.84041364222884, 113.19938590245208 28.840412727613554, 113.19937012376941 28.840400617609014, 113.1993683569681 28.840399404713786, 113.19935927585917 28.840393845920104, 113.19935816321802 28.84039321086648, 113.1993533228251 28.840390640141482, 113.19934575750035 28.840385997487584, 113.19934456389632 28.84038531793324, 113.19932806018267 28.840376621605202, 113.19932162860299 28.840372469332745, 113.19931876705397 28.840370227906764, 113.19931386127824 28.840365537805315, 113.19931167697784 28.84036373405778, 113.19930235671067 28.840357095451953, 113.19928845681267 28.840344987418327, 113.19927416385487 28.840333671320348, 113.1992649024962 28.840325737472575, 113.19926399477337 28.84032500530599, 113.19925869294082 28.840320980066885, 113.19925028862076 28.840313131783315, 113.19924855532932 28.840311691167184, 113.19922751933699 28.840296142182403, 113.1992195345883 28.840290663904, 113.19921667351149 28.840288259905805, 113.19921172018022 28.840283386349636, 113.19921099999503 28.840282713312362, 113.199203253653 28.840275836198085, 113.19919023293305 28.84026295476105, 113.19918838422073 28.840261344451605, 113.19918270903696 28.840256992797233, 113.19916754944774 28.840242339300996, 113.19916586445987 28.84024088791131, 113.19915731523308 28.840234327663467, 113.19915630408376 28.840233600360943, 113.1991479312325 28.840227959931852, 113.19911888285283 28.84020641319662, 113.19911791600981 28.840205738795877, 113.19910250828733 28.840195641109112, 113.19908689287777 28.84018398156628, 113.1990710229551 28.840173003442374, 113.19906085666791 28.840165102223743, 113.19905845697222 28.84016285221455, 113.19905088913961 28.840154755293025, 113.19904727298535 28.84015172837529, 113.19904171316713 28.8401480986541, 113.19903874453307 28.840145576892432, 113.1990364743654 28.840142788106483, 113.19903486707949 28.840139731113066, 113.19903382030411 28.840136048565313, 113.19903368313064 28.840134891482958, 113.19903279107466 28.840131190092617, 113.19903104155233 28.840127734049425, 113.1990285115744 28.84012467548191, 113.19902531250577 28.840122149022484, 113.19902158516359 28.840120265881136, 113.19901749361831 28.840119108950212, 113.19901463972059 28.840118584800894, 113.1990112444492 28.840118218140866, 113.19900782722424 28.840118354120065, 113.19900448335557 28.84011898894593, 113.19899695509076 28.840121010137523, 113.1989953673127 28.84012121998685, 113.1989932975736 28.840121306417647, 113.19899122855158 28.840121207566373, 113.19898918158586 28.84012092445253, 113.1989871777877 28.84012045999605, 113.19898523782297 28.840119818986988, 113.19898338170026 28.840119008036606, 113.19898162856222 28.840118035508524, 113.19897999648994 28.84011691143288, 113.19897850231632 28.840115647403344, 113.19897716145033 28.840114256455248, 113.19897598772248 28.840112752935866, 113.19897499323731 28.84011115235079, 113.19897418825137 28.840109471207597, 113.19897366714774 28.840107974143802, 113.19897292790228 28.840104117792258, 113.19897181301128 28.84010056498191, 113.19896990105818 28.84009728595209, 113.19896727190586 28.840094417668976, 113.198964035375 28.84009207994168, 113.19896032665659 28.840090370417855, 113.19895630066503 28.840089360504873, 113.19895212556723 28.840089092387117, 113.19894797575846 28.84008957726399, 113.19894402457757 28.840090794882, 113.19894043706661 28.84009269438086, 113.19893736307715 28.840095196417877, 113.19893081982838 28.84010173496674, 113.1989228215055 28.840109086678122, 113.19892026960065 28.84011196715021, 113.19891842930926 28.840115241335468, 113.19891737614181 28.8401187748882, 113.1989171533119 28.840122422820393, 113.19891776996265 28.840126035450762, 113.1989192007918 28.84012946454658, 113.19892138709 28.840132569405807, 113.19892423914943 28.840135222630437, 113.19892763994498 28.84013731535383, 113.19893144993586 28.84013876170773, 113.19893551279122 28.840139502345608, 113.19894051153224 28.84013995594651, 113.1989442720133 28.840140932927774, 113.19894770167382 28.840142493479657, 113.19895099149502 28.840144774409076, 113.19895321530116 28.84014689580747, 113.1989572315182 28.840151500193578, 113.19895953315671 28.840155060544074, 113.19896079616025 28.84015842571507, 113.19896128146718 28.840161944022427, 113.19896097005544 28.840165477562152, 113.19895987413096 28.84016888783117, 113.19895788090253 28.84017230844062, 113.19895583927418 28.840174726300532, 113.19894993069738 28.840180498766742, 113.19893979262451 28.8401891885428, 113.19893734169577 28.84019171685676, 113.19893545939478 28.840194598288907, 113.1989342096661 28.840197734952515, 113.19893363496512 28.840201020290305, 113.19893375481543 28.840204342694207, 113.19893433194169 28.8402084184049, 113.19893442256058 28.840210559196418, 113.1989342652973 28.84021250066609, 113.19893387028526 28.840214415741492, 113.19893324216673 28.840216281915673, 113.1989323883221 28.84021807726112, 113.19893140874109 28.840219637410087, 113.198928844626 28.840222723702414, 113.19892200059991 28.84022945363919, 113.19889991050164 28.840248583483937, 113.19889360961272 28.840253471600253, 113.1988914112821 28.840255461821258, 113.19889056387171 28.840256357723334, 113.19888928335054 28.84025786501582, 113.19888544759411 28.84026290891519, 113.19888373440766 28.84026483532656, 113.19887392430263 28.840274424719716, 113.19886960184188 28.84027756244215, 113.19886301500553 28.84028126121322, 113.19885922654474 28.84028283637251, 113.19885560662136 28.84028369057139, 113.19884688442423 28.840284402070743, 113.19884363354502 28.84028490234792, 113.19883342752085 28.8402872321641, 113.19883130197583 28.840287537550466, 113.19882924544534 28.84028764765389, 113.19882718678848 28.840287574585517, 113.19882514699573 28.840287319090372, 113.1988231468646 28.84028688377345, 113.19882120678865 28.84028627307327, 113.19881934654954 28.840285493216733, 113.19881758511362 28.840284552154984, 113.19881594044134 28.840283459483555, 113.19881442930195 28.84028222634347, 113.1988130671022 28.84028086530712, 113.19881196848435 28.840279514163594, 113.19881007373755 28.840276485371113, 113.19880937695321 28.84027503373034, 113.19880743852816 28.840268602344207, 113.19880603281324 28.840265289910644, 113.19880392005169 28.84026228266269, 113.19880118146665 28.84025969621085, 113.19879792234006 28.840257629988532, 113.19879426796572 28.840256163429483, 113.19879035883208 28.840255352914028, 113.19878634522173 28.84025522960156, 113.19878238143369 28.840255798232704, 113.19877861985147 28.84025703694706, 113.19877520508528 28.84025889812355, 113.19877226841221 28.840261310211215, 113.1987555135033 28.84027806511819, 113.19874588610239 28.84028688667639, 113.19874378224966 28.84028915819101, 113.19873376051508 28.840301979889706, 113.19872479346913 28.840311785148916, 113.19870444444446 28.840332134171454, 113.1986939383471 28.84034179529092, 113.19869229543882 28.84034350746714, 113.19868400022735 28.840353331126014, 113.19867247340456 28.84036412075955, 113.19866038832365 28.84037620613278, 113.19865474539174 28.840382152993836))";
        String mergeWkt = gisUtil.mergeWgs84WKTStr(Arrays.asList(wkt1, wkt2));
        log.info(mergeWkt);
    }

    @Test
    void 测试合并WKT2() {
        String wkt1 = "POLYGON ((113.19959061849814 28.841451493780283, 113.19958841430378 28.841454523727982, 113.19958693712579 28.841457878649546, 113.19958624576452 28.84146142499938, 113.19958636774035 28.841465021611832, 113.19958729819798 28.84146852532049, 113.19958900009988 28.84147179665707, 113.19959140570023 28.84147470540303, 113.19959441924213 28.841477135773104, 113.19959792076861 28.84147899102418, 113.19960177089838 28.841480197306268, 113.1996058163734 28.84148070660225, 113.19960989615987 28.8414804986391, 113.1996138478581 28.841479581695, 113.19961821207573 28.84147814584156, 113.19962173153675 28.84147748584983, 113.19962554567714 28.841477049624174, 113.1996288777483 28.84147641669514, 113.19963065679346 28.841475939371104, 113.19963283712688 28.841475233108817, 113.19963650910078 28.841473830713216, 113.19964080876954 28.841472719881494, 113.19964461048237 28.841472392824343, 113.19964841462652 28.841472697175533, 113.19965208712625 28.841473622208348, 113.19965567243378 28.84147521244738, 113.19965979356124 28.841477890447923, 113.1996608024772 28.841478505824107, 113.19966317552078 28.841479862436945, 113.19966504570485 28.841480812133664, 113.19966714520622 28.841481752112156, 113.19967120618644 28.841484156621025, 113.19967797008118 28.84149016126987, 113.19967900392272 28.841491017572295, 113.19968741141139 28.841497512791122, 113.19969549395397 28.84150327893659, 113.19969810641074 28.84150553206601, 113.19971107857886 28.84151861302458, 113.19971548714466 28.84152371110779, 113.19972170394425 28.841532988120214, 113.19972648631031 28.841539468080402, 113.19972774884735 28.841541462198922, 113.19973051465013 28.84154655442248, 113.1997317354809 28.841549426278533, 113.19973970150158 28.8415730136342, 113.19974056354869 28.84157509054311, 113.19974086306213 28.841575694458694, 113.19974162457663 28.841577068060076, 113.19975140249014 28.841592959252118, 113.19975319613671 28.841595386310264, 113.19976852231758 28.841612873524234, 113.19976953145643 28.841613937731886, 113.19977740525208 28.841621620593553, 113.19977909814304 28.84162309101243, 113.19978601102221 28.841628434982397, 113.19978787238892 28.84162971441522, 113.19979862039675 28.841636260702032, 113.19979960292868 28.84163682323551, 113.19981068330405 28.841642777101743, 113.19981193551307 28.841643397955185, 113.19983082835915 28.84165201098733, 113.19985035225459 28.841663110415876, 113.19985148325812 28.84166370885184, 113.1998622189897 28.84166898257293, 113.19986382426434 28.841669691744045, 113.19988187800384 28.84167681306488, 113.19988436946703 28.841677629388258, 113.1998849240116 28.84167777578907, 113.19988697024199 28.841678216426462, 113.19989559870804 28.84167966506387, 113.19989887679813 28.84167997754342, 113.1998999903117 28.84168000428405, 113.19990253888011 28.84167992566092, 113.19991263979713 28.841679057438164, 113.19991548248657 28.84167863358087, 113.19991653323099 28.841678408951644, 113.19991837733161 28.841677933040476, 113.199927917683 28.841675036591994, 113.1999304436296 28.841674447649908, 113.1999396181574 28.841672895401448, 113.19994986398432 28.841671726140774, 113.19995290654369 28.841671169633184, 113.19996168341468 28.841668941151934, 113.19996389042268 28.841668258376, 113.19997208948753 28.841665248453634, 113.19997628646817 28.841664167930546, 113.19998252624863 28.841663067988794, 113.19998578060601 28.841662242918122, 113.19999459297543 28.84165929467285, 113.19999873954737 28.84165825770197, 113.2000073195934 28.84165672959059, 113.20000950965006 28.841656227224846, 113.20002009122041 28.841653241432176, 113.20002181666887 28.8416526781314, 113.20003231681014 28.841648769289975, 113.2000337363385 28.841648183497277, 113.20004045133778 28.841645131224755, 113.2000434040357 28.841643494637385, 113.20004612652104 28.84164168327536, 113.20004934415896 28.841639016421635, 113.20005577877733 28.841632391928925, 113.20005782713466 28.84162987393577, 113.20005852082318 28.84162884471584, 113.20005965275409 28.841626907436353, 113.20006247541463 28.841621262113826, 113.20006351623628 28.84161865499811, 113.20006431220646 28.841616034501534, 113.20006496193729 28.84161257921124, 113.20006557520351 28.841604510935888, 113.20006553773433 28.841601682885788, 113.20006542571983 28.84160059188999, 113.20006513468725 28.84159878398725, 113.20006317522511 28.84158988252341, 113.20006283946329 28.84158635077405, 113.20006296662082 28.841579264363247, 113.2000635867222 28.841574143247694, 113.20006473715188 28.84156977731496, 113.20006726508758 28.841563237475427, 113.20006772068496 28.841561888374265, 113.20007055906943 28.841552100363852, 113.20007078963984 28.841551212243367, 113.20007209164133 28.84154554138858, 113.20007400765014 28.84154075757624, 113.20008019099984 28.841530372508227, 113.20009152749303 28.841515060852533, 113.20009740191975 28.841508214343406, 113.20011254903567 28.841493830801436, 113.20012001967393 28.841487226365594, 113.20012139430476 28.841485882628422, 113.2001265066162 28.841480350936283, 113.20012974766335 28.841477665731098, 113.20013300774367 28.841475846166418, 113.2001365994674 28.84147460151573, 113.20014087509976 28.841473897265374, 113.20014205256511 28.841473853261796, 113.2001462755155 28.841473303412805, 113.2001502773112 28.841471994794233, 113.20015388413152 28.841469984246867, 113.20015693931188 28.841467359100196, 113.2001593101483 28.841464233379245, 113.2001613280551 28.841460857104472, 113.20016284753088 28.841457561732913, 113.20016360297815 28.84145406788757, 113.20016387849641 28.841451360542806, 113.20016479573482 28.841447940179446, 113.20016624035063 28.84144501424303, 113.20016867808704 28.84144179656741, 113.20016896497813 28.841441491586338, 113.20017175165457 28.841439141539986, 113.20017327530171 28.841438132724914, 113.20017505747907 28.841437186311804, 113.20017693988616 28.841436404681904, 113.20017890293546 28.84143579596853, 113.20018092620064 28.84143536650547, 113.20018298862928 28.841435120761407, 113.20018469267441 28.841435072045208, 113.20019136321983 28.841435698155212, 113.20019368209246 28.84143579929565, 113.20019584834834 28.841435785544974, 113.20019951021172 28.841435471347026, 113.20020536054226 28.841434496291907, 113.20020922871937 28.841433496054943, 113.20021168758484 28.84143262071403, 113.200216779202 28.841430002036393, 113.20022542249298 28.84142392427526, 113.20024148184463 28.84141195554316, 113.20025013714569 28.841406328542625, 113.20025553563532 28.841403418078908, 113.20025755068336 28.84140254036084, 113.20025952841283 28.84140189298631, 113.20026157150697 28.841401428938283, 113.20026365811026 28.84140115318081, 113.20026576590188 28.841401068663735, 113.20026769572024 28.8414011672671, 113.2002727500279 28.841401970910592, 113.20027661785518 28.84140225685521, 113.2002804775008 28.841401895221914, 113.2002841903681 28.841400898996667, 113.20028762313086 28.84139930395314, 113.20029065252137 28.841397167368033, 113.20029788046054 28.841390993182518, 113.20030013591706 28.841388713457775, 113.20030192715592 28.841386134018606, 113.20030320383657 28.84138332735704, 113.20030483911016 28.84137862328158, 113.20030563625627 28.841377067292573, 113.20030672454341 28.841375429782335, 113.20030800295517 28.84137390249747, 113.2003094572234 28.841372502483804, 113.20031076970116 28.841371480149622, 113.20033563398707 28.841357154111634, 113.20035229979085 28.841347891481924, 113.20037022705924 28.841339385018134, 113.20038887177402 28.841330023088812, 113.20039081977028 28.841328911639277, 113.20039887177478 28.841323724341486, 113.20040794280942 28.841318978068212, 113.20040978616433 28.841317890458136, 113.20042151684898 28.841310126649482, 113.2004369981514 28.8413019466583, 113.20043898261325 28.84130075335562, 113.20044748358382 28.84129496957724, 113.20044968430625 28.841293235352182, 113.20044972444343 28.841293198804212, 113.20045202708506 28.84129068637544, 113.20045378408386 28.841287852722466, 113.20045392809902 28.841287561051182, 113.20045506031701 28.841284581605496, 113.20045681704866 28.841278140252943, 113.2004573768848 28.841273480089015, 113.2004573350076 28.84127199983317, 113.200456432081 28.841267135100296, 113.20045348277472 28.84125871283388, 113.20045208901789 28.841255718224353, 113.20045010985034 28.841252991156935, 113.20044667343801 28.84124908011935, 113.2004448440314 28.841246472552548, 113.20044416349667 28.84124556494068, 113.20043914514902 28.841239292007014, 113.20043657200799 28.84123665697613, 113.20043468421785 28.84123506400226, 113.20043010771731 28.84123215147359, 113.20042112219734 28.84122795609275, 113.20041872136828 28.841226612338307, 113.20041263442161 28.841222634926325, 113.20040931455975 28.841219900769794, 113.20040487141647 28.841215517610994, 113.20040406928447 28.84121477032666, 113.2003951628631 28.841206933027042, 113.20039420582222 28.84120614315537, 113.20038507201366 28.84119908819284, 113.20037634547516 28.8411927787251, 113.20037479028588 28.841191512258096, 113.20036634985489 28.841183928387856, 113.200355113743 28.84117269227678, 113.20035441282337 28.84117202596219, 113.20034441481339 28.841162989037556, 113.20033696221697 28.841155441544185, 113.20033165365419 28.841149419483063, 113.20033005737547 28.841147814458648, 113.20031378026104 28.841133280725273, 113.20030598525346 28.841125665662044, 113.20030351517937 28.84112362151675, 113.20029383563084 28.84111684740888, 113.20028563806555 28.841110387687735, 113.20024627492431 28.841075665327036, 113.2002382413569 28.84106685650288, 113.20023757159154 28.841066159042317, 113.20022972591 28.841058396467087, 113.2002288541718 28.841057585929853, 113.20021390294787 28.841044519215227, 113.20020588966052 28.841037910813597, 113.20020271132796 28.84103453839631, 113.20019891959801 28.84102959120766, 113.20019825804633 28.841028777677934, 113.20019161960285 28.8410210749267, 113.20018710817152 28.841015169743233, 113.20018478570015 28.84101265228177, 113.20017658674287 28.841005240527068, 113.20017377030364 28.841003117881286, 113.20016347287223 28.840996681619252, 113.20014636388376 28.840984918083564, 113.20014373980486 28.84098264796404, 113.20013936947643 28.840977570571322, 113.20013688160665 28.840975165867597, 113.20013394361813 28.84097319376644, 113.20013065108795 28.840971718423223, 113.20012711112707 28.840970787833108, 113.2001231272346 28.84097007738361, 113.2001184278803 28.840968754510655, 113.2001149132776 28.840967033417133, 113.20011185217415 28.840964736883844, 113.20010936433545 28.8409619547625, 113.20010754709902 28.840958795904367, 113.2001063348695 28.840954950252726, 113.20010617792077 28.84095382447389, 113.20010533154885 28.840950458291534, 113.20010377314141 28.84094729542821, 113.20010155965048 28.840944451470964, 113.20009877196838 28.84094203035237, 113.20009551197117 28.840940120552336, 113.20009189879548 28.840938791864634, 113.20008806448519 28.84093809284619, 113.20008414916525 28.840938049042695, 113.20008029592128 28.840938662054963, 113.20007664557022 28.84093990948042, 113.20007333151439 28.840941745731836, 113.20007047486621 28.840944103703325, 113.20006781612726 28.840946762441362, 113.20006676942793 28.840947898963616, 113.20005615402617 28.84096043232659, 113.20004790405949 28.84096883425735, 113.20004691995392 28.840969918114652, 113.20003908768665 28.840979259648453, 113.20002593918744 28.840991670375345, 113.20001295999288 28.841004760367003, 113.200012061692 28.84100573376165, 113.2000011940701 28.841018384490873, 113.19997837854507 28.841041200013343, 113.1999656166013 28.841052983484104, 113.19995369237967 28.84106490450297, 113.19994360649301 28.8410757684145, 113.19994121174851 28.841077911430965, 113.19993030344834 28.84108649216251, 113.19992841537986 28.84108818687961, 113.19991903336442 28.841097799325848, 113.19991744589481 28.84109965543301, 113.19990909846899 28.841110849437992, 113.19990196656434 28.84112142124509, 113.19990032157247 28.84112348447133, 113.19989422246356 28.841130229279884, 113.19988352072365 28.841140080320756, 113.19987335906292 28.84115017885421, 113.19986225380497 28.841160445311292, 113.19986112812823 28.841161576930666, 113.19985183317607 28.841171747265083, 113.1998416354739 28.841182020409708, 113.1998228190138 28.8412027185133, 113.19981194123021 28.841215636889686, 113.19979442902576 28.841233136296637, 113.19977184331128 28.84125476611178, 113.19975080849868 28.8412767570497, 113.19972914006851 28.84129845720029, 113.19970688676534 28.841321821807405, 113.19970609854856 28.84132270372598, 113.19968627511001 28.841346362923225, 113.1996659478237 28.841367675528613, 113.1996455423828 28.841390024342246, 113.1996331671526 28.84140422783689, 113.19962247044243 28.841414204089777, 113.19962133278298 28.841415359567, 113.19960378283868 28.841434791248485, 113.19960275240517 28.841436038078523, 113.1995935682389 28.84144821290393, 113.19959061849814 28.841451493780283), (113.19999616621556 28.841203746035074, 113.19999412479692 28.841201337414525, 113.1999921736482 28.84119805213349, 113.19999106100266 28.841194777547308, 113.19999067509005 28.841191376486904, 113.19999102996402 28.841187972806065, 113.1999921127011 28.84118469045683, 113.19999388387143 28.841181648970874, 113.19999683859898 28.841178330613317, 113.19999685644643 28.841178314340954, 113.1999992121419 28.84117662984208, 113.20000290097157 28.84117476514123, 113.20000661327175 28.84117365261404, 113.20001049905059 28.841173188030126, 113.20001441386394 28.84117338865924, 113.20001821218804 28.841174247043472, 113.20002175282957 28.84117573127452, 113.20002549701685 28.841178172756422, 113.20002663135678 28.841179120079754, 113.2000330614598 28.84118544824394, 113.20003435381702 28.841186610141122, 113.20004517406561 28.84119549850259, 113.20005989801419 28.841209076731325, 113.20006109251894 28.841210092458393, 113.20006727603608 28.84121493970597, 113.20007710848199 28.841224382289447, 113.200108676397 28.841252092912875, 113.20011382357066 28.841257166669287, 113.20011589115639 28.841258936482912, 113.20012888799987 28.841268591643672, 113.20017412249148 28.84130863701285, 113.20018204114466 28.841316418080417, 113.20018344491483 28.841317668986292, 113.20019111847024 28.84132387075767, 113.20019338196532 28.841326074696152, 113.20019519361824 28.84132818867606, 113.2001976076595 28.84133188297028, 113.20019874592482 28.841334510946, 113.20019910683901 28.84133567137267, 113.20019971211585 28.84133830686291, 113.20020041726035 28.84134329291224, 113.20020049866488 28.841345240491158, 113.20020036529002 28.841347056766722, 113.20020002388574 28.841348851840404, 113.20019947795622 28.84135060728642, 113.20019873310464 28.84135230508846, 113.20019779697567 28.841353927821082, 113.20019667917768 28.84135545882842, 113.20019539118337 28.841356882396987, 113.20019394621194 28.841358183916007, 113.20019235909434 28.841359350026917, 113.20019064612032 28.841360368761077, 113.20018882487084 28.8413612296628, 113.20018691403898 28.84136192389587, 113.20018493323664 28.84136244433502, 113.20018290279423 28.841362785638616, 113.20018084355137 28.84136294430363, 113.20017877664354 28.841362918701574, 113.20017672328468 28.841362709095225, 113.20017470454982 28.841362317635912, 113.20017274115862 28.84136174834143, 113.20017085326269 28.841361007054893, 113.200169210868 28.84136017746858, 113.20016597368232 28.841358059318356, 113.20016473658073 28.84135707669768, 113.20015781721817 28.841350442416353, 113.20015651023878 28.841349297312338, 113.20014857778838 28.84134294671666, 113.20013410378797 28.84132868302474, 113.20013334896721 28.841327978221358, 113.2001255286876 28.841321058302125, 113.20012470485828 28.841320368694518, 113.2001147304045 28.841312471512975, 113.20010964151983 28.841307945671964, 113.20010741527183 28.84130557673516, 113.20010266536912 28.841299740693156, 113.20010034622474 28.84129735955473, 113.20009923836537 28.84129640445742, 113.20009748706565 28.841295057317218, 113.20009260476911 28.84129171232389, 113.20008965388537 28.841289240365917, 113.20008473892948 28.84128440468902, 113.20008387430241 28.841283604708682, 113.20005996279095 28.841262795693257, 113.2000589959598 28.841262006814464, 113.2000538522538 28.841258073007673, 113.2000513643487 28.84125579406397, 113.2000399186988 28.841243694337965, 113.20003799852455 28.84124192402479, 113.20003728994043 28.841241353798345, 113.20003600524333 28.84124040203159, 113.20002774193655 28.841234772894058, 113.20002184861475 28.84123012166192, 113.20001949853368 28.841227905516604, 113.2000097176587 28.841217330486135, 113.19999616621556 28.841203746035074))";
        String wkt2 = "POLYGON ((113.19865474539174 28.840382152993836, 113.19865250779044 28.840385044867464, 113.19865094655249 28.840388262773693, 113.19865012045224 28.840391685571493, 113.198650060589 28.84039518440647, 113.19865076921651 28.840398627561722, 113.19865221965784 28.84040188541646, 113.19865435730993 28.84040483532569, 113.19865710169874 28.84040736623733, 113.19866034950938 28.840409382872803, 113.19866397847494 28.840410809313994, 113.19866785197948 28.84041159186117, 113.1986718242014 28.840411701054585, 113.1986757456025 28.840411132783576, 113.19867946855807 28.840409908441245, 113.1986833225303 28.84040824986629, 113.19868735271653 28.840407260348233, 113.19869136514747 28.84040699939796, 113.19869535737487 28.84040743925647, 113.19869917306171 28.840408562698737, 113.19870266278552 28.840410325730762, 113.19870568988692 28.84041265931127, 113.19870813582455 28.8404154720572, 113.19870995783904 28.84041874919201, 113.19871118937456 28.840422687263494, 113.19871265529027 28.84042603230299, 113.19871484376385 28.840429055905506, 113.19871766829958 28.840431638567974, 113.19872101726202 28.840433678214783, 113.19872475828896 28.84043509423214, 113.19872874352215 28.84043583065424, 113.19873181092997 28.84043612156782, 113.19873604941786 28.840437116245152, 113.19873960268613 28.84043864815584, 113.19874275184412 28.840440756850708, 113.1987453777039 28.84044336252089, 113.19874738088265 28.840446366547738, 113.19874880075663 28.840449945598127, 113.19874933159697 28.84045258847206, 113.19875037999729 28.84045591297408, 113.1987521282371 28.84045900084536, 113.19875451233055 28.8404617390696, 113.19875744501981 28.84046402742751, 113.19876081896813 28.840465782165044, 113.19876451068882 28.840466939058636, 113.19876838506441 28.840467455765864, 113.19877230029263 28.84046731337523, 113.19877611307557 28.840466517098243, 113.19877968386521 28.8404650960787, 113.1987828819702 28.840463102326055, 113.19878559033971 28.840460608811842, 113.19879070301323 28.84045489500206, 113.19879832396849 28.840447972141792, 113.19879927403353 28.840447047147357, 113.19880669838264 28.840439296026176, 113.1988100489895 28.84043664305433, 113.19881342265701 28.840434867132085, 113.19881712129558 28.84043369577042, 113.19882111981741 28.84043315749998, 113.19882568038595 28.840433281141156, 113.19882946541163 28.840433074498215, 113.19883314229793 28.84043225700793, 113.19883658500369 28.840430856693324, 113.19883967551533 28.84042892155619, 113.19884230789226 28.84042651793174, 113.19884439189846 28.84042372821454, 113.19884585609563 28.840420648034183, 113.19884751173996 28.840415996295974, 113.19884930347091 28.840412390523053, 113.19885263682195 28.84040724822118, 113.19885655664908 28.84040208634036, 113.19885826908225 28.840400160775655, 113.19886610325501 28.84039249444043, 113.1988766466838 28.84038368832576, 113.19887833408796 28.84038252629437, 113.19888009042259 28.840381552501576, 113.19888195002986 28.840380740858603, 113.19888389366537 28.84038009976482, 113.19888590121627 28.84037963585435, 113.1988879519074 28.84037935392795, 113.19889002451757 28.840379256903077, 113.19889209759896 28.840379345783766, 113.19889414969839 28.840379619650236, 113.19889615958029 28.840380075668463, 113.19889810644563 28.840380709119447, 113.19889981356987 28.84038144587281, 113.19890319989288 28.840383375924038, 113.1989087913969 28.840387286844383, 113.19891040251329 28.840388641869392, 113.19891176653375 28.84039005309399, 113.19891295817013 28.840391580544576, 113.19891388015421 28.840393071206506, 113.1989154369986 28.84039652066415, 113.19891916319952 28.840407425010913, 113.19891957184325 28.840408497689193, 113.19892587051243 28.84042345780275, 113.19892730571806 28.840426157789686, 113.19892912061093 28.840428945573272, 113.19893166723656 28.840432042402288, 113.19893712738819 28.84043738340446, 113.19893922088394 28.840439159665905, 113.19894275190066 28.840441756376425, 113.19894577748558 28.840444616701102, 113.19894780539634 28.84044744692588, 113.19894911574886 28.840450371395146, 113.19895026300676 28.84045638310968, 113.19895129302017 28.84045974824449, 113.19895303891128 28.840462876103597, 113.19895543548036 28.84046564987799, 113.19895839322847 28.840467965981905, 113.1989618016992 28.840469737921126, 113.19896553360438 28.84047089952309, 113.198969449577 28.840471407408113, 113.19897340337619 28.840471242609382, 113.19897724734851 28.840470411281252, 113.19898083794193 28.840468944469464, 113.19898331556128 28.84046766281912, 113.19898944684245 28.84046505177445, 113.19899255903962 28.840464017854273, 113.19899670077507 28.840463275240825, 113.19900059741457 28.84046324429239, 113.19900442925211 28.840463868176546, 113.19900805565631 28.840465123996232, 113.19901178166305 28.840467211073797, 113.19904052583668 28.84048888172306, 113.19906430097092 28.84050769228182, 113.19907367296271 28.840514684779855, 113.19908318091716 28.84052112742493, 113.19910475457482 28.8405373364161, 113.1991188266617 28.840549946822335, 113.19912077126291 28.840551480429717, 113.19914502134154 28.84056828083841, 113.19916753267803 28.840584869131845, 113.19916888286802 28.840585782794275, 113.19917403517636 28.84058897839836, 113.199203651212 28.84061131069631, 113.19921715719815 28.840621045333044, 113.19923977200447 28.8406363498576, 113.1992628695847 28.840653598751903, 113.19926777874349 28.840657875585862, 113.19927031216982 28.840660675530835, 113.19927280664186 28.84066453933772, 113.19927514008175 28.840667443676445, 113.19927807562381 28.84066988819385, 113.19928149903954 28.840671777768275, 113.19928527711623 28.84067303887216, 113.1992885296397 28.840673811665745, 113.19929265175573 28.84067539595547, 113.19929592967551 28.84067740605353, 113.19929869802995 28.840679941616436, 113.19930091202293 28.840682990220746, 113.199302650369 28.840686786027355, 113.19930452733068 28.840689943127334, 113.1993070726629 28.840692713649062, 113.19931018699204 28.84069498942708, 113.19931374872998 28.8406966816115, 113.19931761882087 28.840697724136838, 113.19932043189887 28.840698220927028, 113.19932492762581 28.84069856838829, 113.19932940064535 28.840698040544655, 113.19933363380724 28.840696663021166, 113.19933742160588 28.840694502692, 113.19934762644019 28.840687159300245, 113.1993497034621 28.840685438957134, 113.19935786033042 28.840677671842947, 113.19936103163982 28.840675333174914, 113.19936417086191 28.840673752849288, 113.19936780323853 28.840672615926724, 113.19937211700781 28.840671897703544, 113.19937609353116 28.84067085931075, 113.19937975093893 28.8406691368416, 113.19938293925658 28.84066680092718, 113.19938552774482 28.84066394735332, 113.19939227540584 28.840654729440242, 113.19939531319606 28.840651647064835, 113.19939867890406 28.84064936245017, 113.1994038577042 28.840647004753077, 113.19940693884348 28.840645279418695, 113.19940962309224 28.8406430997915, 113.19941182514438 28.840640535140565, 113.19941695520964 28.840633299610793, 113.19941855460387 28.840631436629625, 113.19942009953586 28.840630016118322, 113.19942362507551 28.840627520701993, 113.19942781232137 28.840625015602715, 113.19943073889327 28.840622890839153, 113.19943480825444 28.840619330147785, 113.19943811088501 28.840615551870062, 113.19943900212492 28.840614192015334, 113.19944097099665 28.8406100860934, 113.19944375858707 28.840601407831983, 113.1994458931352 28.840597051065952, 113.19944713347218 28.840593604592964, 113.19944756816888 28.840590009542847, 113.19944717975629 28.840586410387296, 113.1994459838435 28.84058295176297, 113.19944469823638 28.84058024380054, 113.19944364561267 28.840576497001297, 113.19944345717212 28.84057301746942, 113.19944403743696 28.84056957165563, 113.19944536444667 28.840566289970546, 113.19944773606379 28.84056278170104, 113.1994497928196 28.840560475732126, 113.19945193642269 28.84055848894995, 113.19945562715155 28.840555979555724, 113.19946047478786 28.840553467251297, 113.19946226467925 28.84055242477056, 113.1994682097459 28.84054855326032, 113.19947225807462 28.840546603182638, 113.19947648904817 28.840545434539276, 113.19948093721351 28.840544841593918, 113.19948468971855 28.840544016168774, 113.19948819908626 28.84054258432665, 113.19949134017818 28.840540597124797, 113.1994940009878 28.840538125423716, 113.19949824238581 28.840533353850233, 113.19950093912435 28.84052934265837, 113.1995016277735 28.840527927845873, 113.1995030668683 28.84052344207095, 113.19950420505344 28.840516612954588, 113.19950439511169 28.84051306881598, 113.19950425833103 28.84051072523856, 113.19950312211341 28.840505659679113, 113.19950094881762 28.840500226441044, 113.1994998733343 28.840498019174202, 113.1994997099054 28.840497737223405, 113.19949771829761 28.84049495940299, 113.1994951874683 28.84049254575243, 113.19949504152332 28.8404924298027, 113.19949196387367 28.8404904110746, 113.19948219906932 28.840485181639846, 113.19948089399927 28.840484538973786, 113.19946652725402 28.84047805867292, 113.19946312992865 28.840476078973314, 113.1994619849557 28.840475268546765, 113.19945178920759 28.840466643145938, 113.19945097495176 28.84046599044307, 113.19944570081832 28.84046198563704, 113.19943730085348 28.84045411678983, 113.1994357614544 28.840452817437768, 113.19941262915874 28.84043523268907, 113.19939726254728 28.840422773134343, 113.19938700860426 28.84041364222884, 113.19938590245208 28.840412727613554, 113.19937012376941 28.840400617609014, 113.1993683569681 28.840399404713786, 113.19935927585917 28.840393845920104, 113.19935816321802 28.84039321086648, 113.1993533228251 28.840390640141482, 113.19934575750035 28.840385997487584, 113.19934456389632 28.84038531793324, 113.19932806018267 28.840376621605202, 113.19932162860299 28.840372469332745, 113.19931876705397 28.840370227906764, 113.19931386127824 28.840365537805315, 113.19931167697784 28.84036373405778, 113.19930235671067 28.840357095451953, 113.19928845681267 28.840344987418327, 113.19927416385487 28.840333671320348, 113.1992649024962 28.840325737472575, 113.19926399477337 28.84032500530599, 113.19925869294082 28.840320980066885, 113.19925028862076 28.840313131783315, 113.19924855532932 28.840311691167184, 113.19922751933699 28.840296142182403, 113.1992195345883 28.840290663904, 113.19921667351149 28.840288259905805, 113.19921172018022 28.840283386349636, 113.19921099999503 28.840282713312362, 113.199203253653 28.840275836198085, 113.19919023293305 28.84026295476105, 113.19918838422073 28.840261344451605, 113.19918270903696 28.840256992797233, 113.19916754944774 28.840242339300996, 113.19916586445987 28.84024088791131, 113.19915731523308 28.840234327663467, 113.19915630408376 28.840233600360943, 113.1991479312325 28.840227959931852, 113.19911888285283 28.84020641319662, 113.19911791600981 28.840205738795877, 113.19910250828733 28.840195641109112, 113.19908689287777 28.84018398156628, 113.1990710229551 28.840173003442374, 113.19906085666791 28.840165102223743, 113.19905845697222 28.84016285221455, 113.19905088913961 28.840154755293025, 113.19904727298535 28.84015172837529, 113.19904171316713 28.8401480986541, 113.19903874453307 28.840145576892432, 113.1990364743654 28.840142788106483, 113.19903486707949 28.840139731113066, 113.19903382030411 28.840136048565313, 113.19903368313064 28.840134891482958, 113.19903279107466 28.840131190092617, 113.19903104155233 28.840127734049425, 113.1990285115744 28.84012467548191, 113.19902531250577 28.840122149022484, 113.19902158516359 28.840120265881136, 113.19901749361831 28.840119108950212, 113.19901463972059 28.840118584800894, 113.1990112444492 28.840118218140866, 113.19900782722424 28.840118354120065, 113.19900448335557 28.84011898894593, 113.19899695509076 28.840121010137523, 113.1989953673127 28.84012121998685, 113.1989932975736 28.840121306417647, 113.19899122855158 28.840121207566373, 113.19898918158586 28.84012092445253, 113.1989871777877 28.84012045999605, 113.19898523782297 28.840119818986988, 113.19898338170026 28.840119008036606, 113.19898162856222 28.840118035508524, 113.19897999648994 28.84011691143288, 113.19897850231632 28.840115647403344, 113.19897716145033 28.840114256455248, 113.19897598772248 28.840112752935866, 113.19897499323731 28.84011115235079, 113.19897418825137 28.840109471207597, 113.19897366714774 28.840107974143802, 113.19897292790228 28.840104117792258, 113.19897181301128 28.84010056498191, 113.19896990105818 28.84009728595209, 113.19896727190586 28.840094417668976, 113.198964035375 28.84009207994168, 113.19896032665659 28.840090370417855, 113.19895630066503 28.840089360504873, 113.19895212556723 28.840089092387117, 113.19894797575846 28.84008957726399, 113.19894402457757 28.840090794882, 113.19894043706661 28.84009269438086, 113.19893736307715 28.840095196417877, 113.19893081982838 28.84010173496674, 113.1989228215055 28.840109086678122, 113.19892026960065 28.84011196715021, 113.19891842930926 28.840115241335468, 113.19891737614181 28.8401187748882, 113.1989171533119 28.840122422820393, 113.19891776996265 28.840126035450762, 113.1989192007918 28.84012946454658, 113.19892138709 28.840132569405807, 113.19892423914943 28.840135222630437, 113.19892763994498 28.84013731535383, 113.19893144993586 28.84013876170773, 113.19893551279122 28.840139502345608, 113.19894051153224 28.84013995594651, 113.1989442720133 28.840140932927774, 113.19894770167382 28.840142493479657, 113.19895099149502 28.840144774409076, 113.19895321530116 28.84014689580747, 113.1989572315182 28.840151500193578, 113.19895953315671 28.840155060544074, 113.19896079616025 28.84015842571507, 113.19896128146718 28.840161944022427, 113.19896097005544 28.840165477562152, 113.19895987413096 28.84016888783117, 113.19895788090253 28.84017230844062, 113.19895583927418 28.840174726300532, 113.19894993069738 28.840180498766742, 113.19893979262451 28.8401891885428, 113.19893734169577 28.84019171685676, 113.19893545939478 28.840194598288907, 113.1989342096661 28.840197734952515, 113.19893363496512 28.840201020290305, 113.19893375481543 28.840204342694207, 113.19893433194169 28.8402084184049, 113.19893442256058 28.840210559196418, 113.1989342652973 28.84021250066609, 113.19893387028526 28.840214415741492, 113.19893324216673 28.840216281915673, 113.1989323883221 28.84021807726112, 113.19893140874109 28.840219637410087, 113.198928844626 28.840222723702414, 113.19892200059991 28.84022945363919, 113.19889991050164 28.840248583483937, 113.19889360961272 28.840253471600253, 113.1988914112821 28.840255461821258, 113.19889056387171 28.840256357723334, 113.19888928335054 28.84025786501582, 113.19888544759411 28.84026290891519, 113.19888373440766 28.84026483532656, 113.19887392430263 28.840274424719716, 113.19886960184188 28.84027756244215, 113.19886301500553 28.84028126121322, 113.19885922654474 28.84028283637251, 113.19885560662136 28.84028369057139, 113.19884688442423 28.840284402070743, 113.19884363354502 28.84028490234792, 113.19883342752085 28.8402872321641, 113.19883130197583 28.840287537550466, 113.19882924544534 28.84028764765389, 113.19882718678848 28.840287574585517, 113.19882514699573 28.840287319090372, 113.1988231468646 28.84028688377345, 113.19882120678865 28.84028627307327, 113.19881934654954 28.840285493216733, 113.19881758511362 28.840284552154984, 113.19881594044134 28.840283459483555, 113.19881442930195 28.84028222634347, 113.1988130671022 28.84028086530712, 113.19881196848435 28.840279514163594, 113.19881007373755 28.840276485371113, 113.19880937695321 28.84027503373034, 113.19880743852816 28.840268602344207, 113.19880603281324 28.840265289910644, 113.19880392005169 28.84026228266269, 113.19880118146665 28.84025969621085, 113.19879792234006 28.840257629988532, 113.19879426796572 28.840256163429483, 113.19879035883208 28.840255352914028, 113.19878634522173 28.84025522960156, 113.19878238143369 28.840255798232704, 113.19877861985147 28.84025703694706, 113.19877520508528 28.84025889812355, 113.19877226841221 28.840261310211215, 113.1987555135033 28.84027806511819, 113.19874588610239 28.84028688667639, 113.19874378224966 28.84028915819101, 113.19873376051508 28.840301979889706, 113.19872479346913 28.840311785148916, 113.19870444444446 28.840332134171454, 113.1986939383471 28.84034179529092, 113.19869229543882 28.84034350746714, 113.19868400022735 28.840353331126014, 113.19867247340456 28.84036412075955, 113.19866038832365 28.84037620613278, 113.19865474539174 28.840382152993836))";
        FarmPlot farmPlot = gisUtil.mergeWgs84WKT(Arrays.asList(wkt1, wkt2));
        log.info("{}", farmPlot.getMu());
        log.info("合并后的WKT: {}", farmPlot.getWkt());
    }

    @Test
    void 测试4维数组() {
        String wkt = "MULTIPOLYGON (((113.19959061849814 28.841451493780283, 113.19958841430378 28.841454523727982, 113.19958693712579 28.841457878649546, 113.19958624576452 28.84146142499938, 113.19958636774035 28.841465021611832, 113.19958729819798 28.84146852532049, 113.19958900009988 28.84147179665707, 113.19959140570023 28.84147470540303, 113.19959441924213 28.841477135773104, 113.19959792076861 28.84147899102418, 113.19960177089838 28.841480197306268, 113.1996058163734 28.84148070660225, 113.19960989615987 28.8414804986391, 113.1996138478581 28.841479581695, 113.19961821207573 28.84147814584156, 113.19962173153675 28.84147748584983, 113.19962554567714 28.841477049624174, 113.1996288777483 28.84147641669514, 113.19963065679346 28.841475939371104, 113.19963283712688 28.841475233108817, 113.19963650910078 28.841473830713216, 113.19964080876954 28.841472719881494, 113.19964461048237 28.841472392824343, 113.19964841462652 28.841472697175533, 113.19965208712625 28.841473622208348, 113.19965567243378 28.84147521244738, 113.19965979356124 28.841477890447923, 113.1996608024772 28.841478505824107, 113.19966317552078 28.841479862436945, 113.19966504570485 28.841480812133664, 113.19966714520622 28.841481752112156, 113.19967120618644 28.841484156621025, 113.19967797008118 28.84149016126987, 113.19967900392272 28.841491017572295, 113.19968741141139 28.841497512791122, 113.19969549395397 28.84150327893659, 113.19969810641074 28.84150553206601, 113.19971107857886 28.84151861302458, 113.19971548714466 28.84152371110779, 113.19972170394425 28.841532988120214, 113.19972648631031 28.841539468080402, 113.19972774884735 28.841541462198922, 113.19973051465013 28.84154655442248, 113.1997317354809 28.841549426278533, 113.19973970150158 28.8415730136342, 113.19974056354869 28.84157509054311, 113.19974086306213 28.841575694458694, 113.19974162457663 28.841577068060076, 113.19975140249014 28.841592959252118, 113.19975319613671 28.841595386310264, 113.19976852231758 28.841612873524234, 113.19976953145643 28.841613937731886, 113.19977740525208 28.841621620593553, 113.19977909814304 28.84162309101243, 113.19978601102221 28.841628434982397, 113.19978787238892 28.84162971441522, 113.19979862039675 28.841636260702032, 113.19979960292868 28.84163682323551, 113.19981068330405 28.841642777101743, 113.19981193551307 28.841643397955185, 113.19983082835915 28.84165201098733, 113.19985035225459 28.841663110415876, 113.19985148325812 28.84166370885184, 113.1998622189897 28.84166898257293, 113.19986382426434 28.841669691744045, 113.19988187800384 28.84167681306488, 113.19988436946703 28.841677629388258, 113.1998849240116 28.84167777578907, 113.19988697024199 28.841678216426462, 113.19989559870804 28.84167966506387, 113.19989887679813 28.84167997754342, 113.1998999903117 28.84168000428405, 113.19990253888011 28.84167992566092, 113.19991263979713 28.841679057438164, 113.19991548248657 28.84167863358087, 113.19991653323099 28.841678408951644, 113.19991837733161 28.841677933040476, 113.199927917683 28.841675036591994, 113.1999304436296 28.841674447649908, 113.1999396181574 28.841672895401448, 113.19994986398432 28.841671726140774, 113.19995290654369 28.841671169633184, 113.19996168341468 28.841668941151934, 113.19996389042268 28.841668258376, 113.19997208948753 28.841665248453634, 113.19997628646817 28.841664167930546, 113.19998252624863 28.841663067988794, 113.19998578060601 28.841662242918122, 113.19999459297543 28.84165929467285, 113.19999873954737 28.84165825770197, 113.2000073195934 28.84165672959059, 113.20000950965006 28.841656227224846, 113.20002009122041 28.841653241432176, 113.20002181666887 28.8416526781314, 113.20003231681014 28.841648769289975, 113.2000337363385 28.841648183497277, 113.20004045133778 28.841645131224755, 113.2000434040357 28.841643494637385, 113.20004612652104 28.84164168327536, 113.20004934415896 28.841639016421635, 113.20005577877733 28.841632391928925, 113.20005782713466 28.84162987393577, 113.20005852082318 28.84162884471584, 113.20005965275409 28.841626907436353, 113.20006247541463 28.841621262113826, 113.20006351623628 28.84161865499811, 113.20006431220646 28.841616034501534, 113.20006496193729 28.84161257921124, 113.20006557520351 28.841604510935888, 113.20006553773433 28.841601682885788, 113.20006542571983 28.84160059188999, 113.20006513468725 28.84159878398725, 113.20006317522511 28.84158988252341, 113.20006283946329 28.84158635077405, 113.20006296662082 28.841579264363247, 113.2000635867222 28.841574143247694, 113.20006473715188 28.84156977731496, 113.20006726508758 28.841563237475427, 113.20006772068496 28.841561888374265, 113.20007055906943 28.841552100363852, 113.20007078963984 28.841551212243367, 113.20007209164133 28.84154554138858, 113.20007400765014 28.84154075757624, 113.20008019099984 28.841530372508227, 113.20009152749303 28.841515060852533, 113.20009740191975 28.841508214343406, 113.20011254903567 28.841493830801436, 113.20012001967393 28.841487226365594, 113.20012139430476 28.841485882628422, 113.2001265066162 28.841480350936283, 113.20012974766335 28.841477665731098, 113.20013300774367 28.841475846166418, 113.2001365994674 28.84147460151573, 113.20014087509976 28.841473897265374, 113.20014205256511 28.841473853261796, 113.2001462755155 28.841473303412805, 113.2001502773112 28.841471994794233, 113.20015388413152 28.841469984246867, 113.20015693931188 28.841467359100196, 113.2001593101483 28.841464233379245, 113.2001613280551 28.841460857104472, 113.20016284753088 28.841457561732913, 113.20016360297815 28.84145406788757, 113.20016387849641 28.841451360542806, 113.20016479573482 28.841447940179446, 113.20016624035063 28.84144501424303, 113.20016867808704 28.84144179656741, 113.20016896497813 28.841441491586338, 113.20017175165457 28.841439141539986, 113.20017327530171 28.841438132724914, 113.20017505747907 28.841437186311804, 113.20017693988616 28.841436404681904, 113.20017890293546 28.84143579596853, 113.20018092620064 28.84143536650547, 113.20018298862928 28.841435120761407, 113.20018469267441 28.841435072045208, 113.20019136321983 28.841435698155212, 113.20019368209246 28.84143579929565, 113.20019584834834 28.841435785544974, 113.20019951021172 28.841435471347026, 113.20020536054226 28.841434496291907, 113.20020922871937 28.841433496054943, 113.20021168758484 28.84143262071403, 113.200216779202 28.841430002036393, 113.20022542249298 28.84142392427526, 113.20024148184463 28.84141195554316, 113.20025013714569 28.841406328542625, 113.20025553563532 28.841403418078908, 113.20025755068336 28.84140254036084, 113.20025952841283 28.84140189298631, 113.20026157150697 28.841401428938283, 113.20026365811026 28.84140115318081, 113.20026576590188 28.841401068663735, 113.20026769572024 28.8414011672671, 113.2002727500279 28.841401970910592, 113.20027661785518 28.84140225685521, 113.2002804775008 28.841401895221914, 113.2002841903681 28.841400898996667, 113.20028762313086 28.84139930395314, 113.20029065252137 28.841397167368033, 113.20029788046054 28.841390993182518, 113.20030013591706 28.841388713457775, 113.20030192715592 28.841386134018606, 113.20030320383657 28.84138332735704, 113.20030483911016 28.84137862328158, 113.20030563625627 28.841377067292573, 113.20030672454341 28.841375429782335, 113.20030800295517 28.84137390249747, 113.2003094572234 28.841372502483804, 113.20031076970116 28.841371480149622, 113.20033563398707 28.841357154111634, 113.20035229979085 28.841347891481924, 113.20037022705924 28.841339385018134, 113.20038887177402 28.841330023088812, 113.20039081977028 28.841328911639277, 113.20039887177478 28.841323724341486, 113.20040794280942 28.841318978068212, 113.20040978616433 28.841317890458136, 113.20042151684898 28.841310126649482, 113.2004369981514 28.8413019466583, 113.20043898261325 28.84130075335562, 113.20044748358382 28.84129496957724, 113.20044968430625 28.841293235352182, 113.20044972444343 28.841293198804212, 113.20045202708506 28.84129068637544, 113.20045378408386 28.841287852722466, 113.20045392809902 28.841287561051182, 113.20045506031701 28.841284581605496, 113.20045681704866 28.841278140252943, 113.2004573768848 28.841273480089015, 113.2004573350076 28.84127199983317, 113.200456432081 28.841267135100296, 113.20045348277472 28.84125871283388, 113.20045208901789 28.841255718224353, 113.20045010985034 28.841252991156935, 113.20044667343801 28.84124908011935, 113.2004448440314 28.841246472552548, 113.20044416349667 28.84124556494068, 113.20043914514902 28.841239292007014, 113.20043657200799 28.84123665697613, 113.20043468421785 28.84123506400226, 113.20043010771731 28.84123215147359, 113.20042112219734 28.84122795609275, 113.20041872136828 28.841226612338307, 113.20041263442161 28.841222634926325, 113.20040931455975 28.841219900769794, 113.20040487141647 28.841215517610994, 113.20040406928447 28.84121477032666, 113.2003951628631 28.841206933027042, 113.20039420582222 28.84120614315537, 113.20038507201366 28.84119908819284, 113.20037634547516 28.8411927787251, 113.20037479028588 28.841191512258096, 113.20036634985489 28.841183928387856, 113.200355113743 28.84117269227678, 113.20035441282337 28.84117202596219, 113.20034441481339 28.841162989037556, 113.20033696221697 28.841155441544185, 113.20033165365419 28.841149419483063, 113.20033005737547 28.841147814458648, 113.20031378026104 28.841133280725273, 113.20030598525346 28.841125665662044, 113.20030351517937 28.84112362151675, 113.20029383563084 28.84111684740888, 113.20028563806555 28.841110387687735, 113.20024627492431 28.841075665327036, 113.2002382413569 28.84106685650288, 113.20023757159154 28.841066159042317, 113.20022972591 28.841058396467087, 113.2002288541718 28.841057585929853, 113.20021390294787 28.841044519215227, 113.20020588966052 28.841037910813597, 113.20020271132796 28.84103453839631, 113.20019891959801 28.84102959120766, 113.20019825804633 28.841028777677934, 113.20019161960285 28.8410210749267, 113.20018710817152 28.841015169743233, 113.20018478570015 28.84101265228177, 113.20017658674287 28.841005240527068, 113.20017377030364 28.841003117881286, 113.20016347287223 28.840996681619252, 113.20014636388376 28.840984918083564, 113.20014373980486 28.84098264796404, 113.20013936947643 28.840977570571322, 113.20013688160665 28.840975165867597, 113.20013394361813 28.84097319376644, 113.20013065108795 28.840971718423223, 113.20012711112707 28.840970787833108, 113.2001231272346 28.84097007738361, 113.2001184278803 28.840968754510655, 113.2001149132776 28.840967033417133, 113.20011185217415 28.840964736883844, 113.20010936433545 28.8409619547625, 113.20010754709902 28.840958795904367, 113.2001063348695 28.840954950252726, 113.20010617792077 28.84095382447389, 113.20010533154885 28.840950458291534, 113.20010377314141 28.84094729542821, 113.20010155965048 28.840944451470964, 113.20009877196838 28.84094203035237, 113.20009551197117 28.840940120552336, 113.20009189879548 28.840938791864634, 113.20008806448519 28.84093809284619, 113.20008414916525 28.840938049042695, 113.20008029592128 28.840938662054963, 113.20007664557022 28.84093990948042, 113.20007333151439 28.840941745731836, 113.20007047486621 28.840944103703325, 113.20006781612726 28.840946762441362, 113.20006676942793 28.840947898963616, 113.20005615402617 28.84096043232659, 113.20004790405949 28.84096883425735, 113.20004691995392 28.840969918114652, 113.20003908768665 28.840979259648453, 113.20002593918744 28.840991670375345, 113.20001295999288 28.841004760367003, 113.200012061692 28.84100573376165, 113.2000011940701 28.841018384490873, 113.19997837854507 28.841041200013343, 113.1999656166013 28.841052983484104, 113.19995369237967 28.84106490450297, 113.19994360649301 28.8410757684145, 113.19994121174851 28.841077911430965, 113.19993030344834 28.84108649216251, 113.19992841537986 28.84108818687961, 113.19991903336442 28.841097799325848, 113.19991744589481 28.84109965543301, 113.19990909846899 28.841110849437992, 113.19990196656434 28.84112142124509, 113.19990032157247 28.84112348447133, 113.19989422246356 28.841130229279884, 113.19988352072365 28.841140080320756, 113.19987335906292 28.84115017885421, 113.19986225380497 28.841160445311292, 113.19986112812823 28.841161576930666, 113.19985183317607 28.841171747265083, 113.1998416354739 28.841182020409708, 113.1998228190138 28.8412027185133, 113.19981194123021 28.841215636889686, 113.19979442902576 28.841233136296637, 113.19977184331128 28.84125476611178, 113.19975080849868 28.8412767570497, 113.19972914006851 28.84129845720029, 113.19970688676534 28.841321821807405, 113.19970609854856 28.84132270372598, 113.19968627511001 28.841346362923225, 113.1996659478237 28.841367675528613, 113.1996455423828 28.841390024342246, 113.1996331671526 28.84140422783689, 113.19962247044243 28.841414204089777, 113.19962133278298 28.841415359567, 113.19960378283868 28.841434791248485, 113.19960275240517 28.841436038078523, 113.1995935682389 28.84144821290393, 113.19959061849814 28.841451493780283), (113.19999616621556 28.841203746035074, 113.19999412479692 28.841201337414525, 113.1999921736482 28.84119805213349, 113.19999106100266 28.841194777547308, 113.19999067509005 28.841191376486904, 113.19999102996402 28.841187972806065, 113.1999921127011 28.84118469045683, 113.19999388387143 28.841181648970874, 113.19999683859898 28.841178330613317, 113.19999685644643 28.841178314340954, 113.1999992121419 28.84117662984208, 113.20000290097157 28.84117476514123, 113.20000661327175 28.84117365261404, 113.20001049905059 28.841173188030126, 113.20001441386394 28.84117338865924, 113.20001821218804 28.841174247043472, 113.20002175282957 28.84117573127452, 113.20002549701685 28.841178172756422, 113.20002663135678 28.841179120079754, 113.2000330614598 28.84118544824394, 113.20003435381702 28.841186610141122, 113.20004517406561 28.84119549850259, 113.20005989801419 28.841209076731325, 113.20006109251894 28.841210092458393, 113.20006727603608 28.84121493970597, 113.20007710848199 28.841224382289447, 113.200108676397 28.841252092912875, 113.20011382357066 28.841257166669287, 113.20011589115639 28.841258936482912, 113.20012888799987 28.841268591643672, 113.20017412249148 28.84130863701285, 113.20018204114466 28.841316418080417, 113.20018344491483 28.841317668986292, 113.20019111847024 28.84132387075767, 113.20019338196532 28.841326074696152, 113.20019519361824 28.84132818867606, 113.2001976076595 28.84133188297028, 113.20019874592482 28.841334510946, 113.20019910683901 28.84133567137267, 113.20019971211585 28.84133830686291, 113.20020041726035 28.84134329291224, 113.20020049866488 28.841345240491158, 113.20020036529002 28.841347056766722, 113.20020002388574 28.841348851840404, 113.20019947795622 28.84135060728642, 113.20019873310464 28.84135230508846, 113.20019779697567 28.841353927821082, 113.20019667917768 28.84135545882842, 113.20019539118337 28.841356882396987, 113.20019394621194 28.841358183916007, 113.20019235909434 28.841359350026917, 113.20019064612032 28.841360368761077, 113.20018882487084 28.8413612296628, 113.20018691403898 28.84136192389587, 113.20018493323664 28.84136244433502, 113.20018290279423 28.841362785638616, 113.20018084355137 28.84136294430363, 113.20017877664354 28.841362918701574, 113.20017672328468 28.841362709095225, 113.20017470454982 28.841362317635912, 113.20017274115862 28.84136174834143, 113.20017085326269 28.841361007054893, 113.200169210868 28.84136017746858, 113.20016597368232 28.841358059318356, 113.20016473658073 28.84135707669768, 113.20015781721817 28.841350442416353, 113.20015651023878 28.841349297312338, 113.20014857778838 28.84134294671666, 113.20013410378797 28.84132868302474, 113.20013334896721 28.841327978221358, 113.2001255286876 28.841321058302125, 113.20012470485828 28.841320368694518, 113.2001147304045 28.841312471512975, 113.20010964151983 28.841307945671964, 113.20010741527183 28.84130557673516, 113.20010266536912 28.841299740693156, 113.20010034622474 28.84129735955473, 113.20009923836537 28.84129640445742, 113.20009748706565 28.841295057317218, 113.20009260476911 28.84129171232389, 113.20008965388537 28.841289240365917, 113.20008473892948 28.84128440468902, 113.20008387430241 28.841283604708682, 113.20005996279095 28.841262795693257, 113.2000589959598 28.841262006814464, 113.2000538522538 28.841258073007673, 113.2000513643487 28.84125579406397, 113.2000399186988 28.841243694337965, 113.20003799852455 28.84124192402479, 113.20003728994043 28.841241353798345, 113.20003600524333 28.84124040203159, 113.20002774193655 28.841234772894058, 113.20002184861475 28.84123012166192, 113.20001949853368 28.841227905516604, 113.2000097176587 28.841217330486135, 113.19999616621556 28.841203746035074)), ((113.19865474539174 28.840382152993836, 113.19865250779044 28.840385044867464, 113.19865094655249 28.840388262773693, 113.19865012045224 28.840391685571493, 113.198650060589 28.84039518440647, 113.19865076921651 28.840398627561722, 113.19865221965784 28.84040188541646, 113.19865435730993 28.84040483532569, 113.19865710169874 28.84040736623733, 113.19866034950938 28.840409382872803, 113.19866397847494 28.840410809313994, 113.19866785197948 28.84041159186117, 113.1986718242014 28.840411701054585, 113.1986757456025 28.840411132783576, 113.19867946855807 28.840409908441245, 113.1986833225303 28.84040824986629, 113.19868735271653 28.840407260348233, 113.19869136514747 28.84040699939796, 113.19869535737487 28.84040743925647, 113.19869917306171 28.840408562698737, 113.19870266278552 28.840410325730762, 113.19870568988692 28.84041265931127, 113.19870813582455 28.8404154720572, 113.19870995783904 28.84041874919201, 113.19871118937456 28.840422687263494, 113.19871265529027 28.84042603230299, 113.19871484376385 28.840429055905506, 113.19871766829958 28.840431638567974, 113.19872101726202 28.840433678214783, 113.19872475828896 28.84043509423214, 113.19872874352215 28.84043583065424, 113.19873181092997 28.84043612156782, 113.19873604941786 28.840437116245152, 113.19873960268613 28.84043864815584, 113.19874275184412 28.840440756850708, 113.1987453777039 28.84044336252089, 113.19874738088265 28.840446366547738, 113.19874880075663 28.840449945598127, 113.19874933159697 28.84045258847206, 113.19875037999729 28.84045591297408, 113.1987521282371 28.84045900084536, 113.19875451233055 28.8404617390696, 113.19875744501981 28.84046402742751, 113.19876081896813 28.840465782165044, 113.19876451068882 28.840466939058636, 113.19876838506441 28.840467455765864, 113.19877230029263 28.84046731337523, 113.19877611307557 28.840466517098243, 113.19877968386521 28.8404650960787, 113.1987828819702 28.840463102326055, 113.19878559033971 28.840460608811842, 113.19879070301323 28.84045489500206, 113.19879832396849 28.840447972141792, 113.19879927403353 28.840447047147357, 113.19880669838264 28.840439296026176, 113.1988100489895 28.84043664305433, 113.19881342265701 28.840434867132085, 113.19881712129558 28.84043369577042, 113.19882111981741 28.84043315749998, 113.19882568038595 28.840433281141156, 113.19882946541163 28.840433074498215, 113.19883314229793 28.84043225700793, 113.19883658500369 28.840430856693324, 113.19883967551533 28.84042892155619, 113.19884230789226 28.84042651793174, 113.19884439189846 28.84042372821454, 113.19884585609563 28.840420648034183, 113.19884751173996 28.840415996295974, 113.19884930347091 28.840412390523053, 113.19885263682195 28.84040724822118, 113.19885655664908 28.84040208634036, 113.19885826908225 28.840400160775655, 113.19886610325501 28.84039249444043, 113.1988766466838 28.84038368832576, 113.19887833408796 28.84038252629437, 113.19888009042259 28.840381552501576, 113.19888195002986 28.840380740858603, 113.19888389366537 28.84038009976482, 113.19888590121627 28.84037963585435, 113.1988879519074 28.84037935392795, 113.19889002451757 28.840379256903077, 113.19889209759896 28.840379345783766, 113.19889414969839 28.840379619650236, 113.19889615958029 28.840380075668463, 113.19889810644563 28.840380709119447, 113.19889981356987 28.84038144587281, 113.19890319989288 28.840383375924038, 113.1989087913969 28.840387286844383, 113.19891040251329 28.840388641869392, 113.19891176653375 28.84039005309399, 113.19891295817013 28.840391580544576, 113.19891388015421 28.840393071206506, 113.1989154369986 28.84039652066415, 113.19891916319952 28.840407425010913, 113.19891957184325 28.840408497689193, 113.19892587051243 28.84042345780275, 113.19892730571806 28.840426157789686, 113.19892912061093 28.840428945573272, 113.19893166723656 28.840432042402288, 113.19893712738819 28.84043738340446, 113.19893922088394 28.840439159665905, 113.19894275190066 28.840441756376425, 113.19894577748558 28.840444616701102, 113.19894780539634 28.84044744692588, 113.19894911574886 28.840450371395146, 113.19895026300676 28.84045638310968, 113.19895129302017 28.84045974824449, 113.19895303891128 28.840462876103597, 113.19895543548036 28.84046564987799, 113.19895839322847 28.840467965981905, 113.1989618016992 28.840469737921126, 113.19896553360438 28.84047089952309, 113.198969449577 28.840471407408113, 113.19897340337619 28.840471242609382, 113.19897724734851 28.840470411281252, 113.19898083794193 28.840468944469464, 113.19898331556128 28.84046766281912, 113.19898944684245 28.84046505177445, 113.19899255903962 28.840464017854273, 113.19899670077507 28.840463275240825, 113.19900059741457 28.84046324429239, 113.19900442925211 28.840463868176546, 113.19900805565631 28.840465123996232, 113.19901178166305 28.840467211073797, 113.19904052583668 28.84048888172306, 113.19906430097092 28.84050769228182, 113.19907367296271 28.840514684779855, 113.19908318091716 28.84052112742493, 113.19910475457482 28.8405373364161, 113.1991188266617 28.840549946822335, 113.19912077126291 28.840551480429717, 113.19914502134154 28.84056828083841, 113.19916753267803 28.840584869131845, 113.19916888286802 28.840585782794275, 113.19917403517636 28.84058897839836, 113.199203651212 28.84061131069631, 113.19921715719815 28.840621045333044, 113.19923977200447 28.8406363498576, 113.1992628695847 28.840653598751903, 113.19926777874349 28.840657875585862, 113.19927031216982 28.840660675530835, 113.19927280664186 28.84066453933772, 113.19927514008175 28.840667443676445, 113.19927807562381 28.84066988819385, 113.19928149903954 28.840671777768275, 113.19928527711623 28.84067303887216, 113.1992885296397 28.840673811665745, 113.19929265175573 28.84067539595547, 113.19929592967551 28.84067740605353, 113.19929869802995 28.840679941616436, 113.19930091202293 28.840682990220746, 113.199302650369 28.840686786027355, 113.19930452733068 28.840689943127334, 113.1993070726629 28.840692713649062, 113.19931018699204 28.84069498942708, 113.19931374872998 28.8406966816115, 113.19931761882087 28.840697724136838, 113.19932043189887 28.840698220927028, 113.19932492762581 28.84069856838829, 113.19932940064535 28.840698040544655, 113.19933363380724 28.840696663021166, 113.19933742160588 28.840694502692, 113.19934762644019 28.840687159300245, 113.1993497034621 28.840685438957134, 113.19935786033042 28.840677671842947, 113.19936103163982 28.840675333174914, 113.19936417086191 28.840673752849288, 113.19936780323853 28.840672615926724, 113.19937211700781 28.840671897703544, 113.19937609353116 28.84067085931075, 113.19937975093893 28.8406691368416, 113.19938293925658 28.84066680092718, 113.19938552774482 28.84066394735332, 113.19939227540584 28.840654729440242, 113.19939531319606 28.840651647064835, 113.19939867890406 28.84064936245017, 113.1994038577042 28.840647004753077, 113.19940693884348 28.840645279418695, 113.19940962309224 28.8406430997915, 113.19941182514438 28.840640535140565, 113.19941695520964 28.840633299610793, 113.19941855460387 28.840631436629625, 113.19942009953586 28.840630016118322, 113.19942362507551 28.840627520701993, 113.19942781232137 28.840625015602715, 113.19943073889327 28.840622890839153, 113.19943480825444 28.840619330147785, 113.19943811088501 28.840615551870062, 113.19943900212492 28.840614192015334, 113.19944097099665 28.8406100860934, 113.19944375858707 28.840601407831983, 113.1994458931352 28.840597051065952, 113.19944713347218 28.840593604592964, 113.19944756816888 28.840590009542847, 113.19944717975629 28.840586410387296, 113.1994459838435 28.84058295176297, 113.19944469823638 28.84058024380054, 113.19944364561267 28.840576497001297, 113.19944345717212 28.84057301746942, 113.19944403743696 28.84056957165563, 113.19944536444667 28.840566289970546, 113.19944773606379 28.84056278170104, 113.1994497928196 28.840560475732126, 113.19945193642269 28.84055848894995, 113.19945562715155 28.840555979555724, 113.19946047478786 28.840553467251297, 113.19946226467925 28.84055242477056, 113.1994682097459 28.84054855326032, 113.19947225807462 28.840546603182638, 113.19947648904817 28.840545434539276, 113.19948093721351 28.840544841593918, 113.19948468971855 28.840544016168774, 113.19948819908626 28.84054258432665, 113.19949134017818 28.840540597124797, 113.1994940009878 28.840538125423716, 113.19949824238581 28.840533353850233, 113.19950093912435 28.84052934265837, 113.1995016277735 28.840527927845873, 113.1995030668683 28.84052344207095, 113.19950420505344 28.840516612954588, 113.19950439511169 28.84051306881598, 113.19950425833103 28.84051072523856, 113.19950312211341 28.840505659679113, 113.19950094881762 28.840500226441044, 113.1994998733343 28.840498019174202, 113.1994997099054 28.840497737223405, 113.19949771829761 28.84049495940299, 113.1994951874683 28.84049254575243, 113.19949504152332 28.8404924298027, 113.19949196387367 28.8404904110746, 113.19948219906932 28.840485181639846, 113.19948089399927 28.840484538973786, 113.19946652725402 28.84047805867292, 113.19946312992865 28.840476078973314, 113.1994619849557 28.840475268546765, 113.19945178920759 28.840466643145938, 113.19945097495176 28.84046599044307, 113.19944570081832 28.84046198563704, 113.19943730085348 28.84045411678983, 113.1994357614544 28.840452817437768, 113.19941262915874 28.84043523268907, 113.19939726254728 28.840422773134343, 113.19938700860426 28.84041364222884, 113.19938590245208 28.840412727613554, 113.19937012376941 28.840400617609014, 113.1993683569681 28.840399404713786, 113.19935927585917 28.840393845920104, 113.19935816321802 28.84039321086648, 113.1993533228251 28.840390640141482, 113.19934575750035 28.840385997487584, 113.19934456389632 28.84038531793324, 113.19932806018267 28.840376621605202, 113.19932162860299 28.840372469332745, 113.19931876705397 28.840370227906764, 113.19931386127824 28.840365537805315, 113.19931167697784 28.84036373405778, 113.19930235671067 28.840357095451953, 113.19928845681267 28.840344987418327, 113.19927416385487 28.840333671320348, 113.1992649024962 28.840325737472575, 113.19926399477337 28.84032500530599, 113.19925869294082 28.840320980066885, 113.19925028862076 28.840313131783315, 113.19924855532932 28.840311691167184, 113.19922751933699 28.840296142182403, 113.1992195345883 28.840290663904, 113.19921667351149 28.840288259905805, 113.19921172018022 28.840283386349636, 113.19921099999503 28.840282713312362, 113.199203253653 28.840275836198085, 113.19919023293305 28.84026295476105, 113.19918838422073 28.840261344451605, 113.19918270903696 28.840256992797233, 113.19916754944774 28.840242339300996, 113.19916586445987 28.84024088791131, 113.19915731523308 28.840234327663467, 113.19915630408376 28.840233600360943, 113.1991479312325 28.840227959931852, 113.19911888285283 28.84020641319662, 113.19911791600981 28.840205738795877, 113.19910250828733 28.840195641109112, 113.19908689287777 28.84018398156628, 113.1990710229551 28.840173003442374, 113.19906085666791 28.840165102223743, 113.19905845697222 28.84016285221455, 113.19905088913961 28.840154755293025, 113.19904727298535 28.84015172837529, 113.19904171316713 28.8401480986541, 113.19903874453307 28.840145576892432, 113.1990364743654 28.840142788106483, 113.19903486707949 28.840139731113066, 113.19903382030411 28.840136048565313, 113.19903368313064 28.840134891482958, 113.19903279107466 28.840131190092617, 113.19903104155233 28.840127734049425, 113.1990285115744 28.84012467548191, 113.19902531250577 28.840122149022484, 113.19902158516359 28.840120265881136, 113.19901749361831 28.840119108950212, 113.19901463972059 28.840118584800894, 113.1990112444492 28.840118218140866, 113.19900782722424 28.840118354120065, 113.19900448335557 28.84011898894593, 113.19899695509076 28.840121010137523, 113.1989953673127 28.84012121998685, 113.1989932975736 28.840121306417647, 113.19899122855158 28.840121207566373, 113.19898918158586 28.84012092445253, 113.1989871777877 28.84012045999605, 113.19898523782297 28.840119818986988, 113.19898338170026 28.840119008036606, 113.19898162856222 28.840118035508524, 113.19897999648994 28.84011691143288, 113.19897850231632 28.840115647403344, 113.19897716145033 28.840114256455248, 113.19897598772248 28.840112752935866, 113.19897499323731 28.84011115235079, 113.19897418825137 28.840109471207597, 113.19897366714774 28.840107974143802, 113.19897292790228 28.840104117792258, 113.19897181301128 28.84010056498191, 113.19896990105818 28.84009728595209, 113.19896727190586 28.840094417668976, 113.198964035375 28.84009207994168, 113.19896032665659 28.840090370417855, 113.19895630066503 28.840089360504873, 113.19895212556723 28.840089092387117, 113.19894797575846 28.84008957726399, 113.19894402457757 28.840090794882, 113.19894043706661 28.84009269438086, 113.19893736307715 28.840095196417877, 113.19893081982838 28.84010173496674, 113.1989228215055 28.840109086678122, 113.19892026960065 28.84011196715021, 113.19891842930926 28.840115241335468, 113.19891737614181 28.8401187748882, 113.1989171533119 28.840122422820393, 113.19891776996265 28.840126035450762, 113.1989192007918 28.84012946454658, 113.19892138709 28.840132569405807, 113.19892423914943 28.840135222630437, 113.19892763994498 28.84013731535383, 113.19893144993586 28.84013876170773, 113.19893551279122 28.840139502345608, 113.19894051153224 28.84013995594651, 113.1989442720133 28.840140932927774, 113.19894770167382 28.840142493479657, 113.19895099149502 28.840144774409076, 113.19895321530116 28.84014689580747, 113.1989572315182 28.840151500193578, 113.19895953315671 28.840155060544074, 113.19896079616025 28.84015842571507, 113.19896128146718 28.840161944022427, 113.19896097005544 28.840165477562152, 113.19895987413096 28.84016888783117, 113.19895788090253 28.84017230844062, 113.19895583927418 28.840174726300532, 113.19894993069738 28.840180498766742, 113.19893979262451 28.8401891885428, 113.19893734169577 28.84019171685676, 113.19893545939478 28.840194598288907, 113.1989342096661 28.840197734952515, 113.19893363496512 28.840201020290305, 113.19893375481543 28.840204342694207, 113.19893433194169 28.8402084184049, 113.19893442256058 28.840210559196418, 113.1989342652973 28.84021250066609, 113.19893387028526 28.840214415741492, 113.19893324216673 28.840216281915673, 113.1989323883221 28.84021807726112, 113.19893140874109 28.840219637410087, 113.198928844626 28.840222723702414, 113.19892200059991 28.84022945363919, 113.19889991050164 28.840248583483937, 113.19889360961272 28.840253471600253, 113.1988914112821 28.840255461821258, 113.19889056387171 28.840256357723334, 113.19888928335054 28.84025786501582, 113.19888544759411 28.84026290891519, 113.19888373440766 28.84026483532656, 113.19887392430263 28.840274424719716, 113.19886960184188 28.84027756244215, 113.19886301500553 28.84028126121322, 113.19885922654474 28.84028283637251, 113.19885560662136 28.84028369057139, 113.19884688442423 28.840284402070743, 113.19884363354502 28.84028490234792, 113.19883342752085 28.8402872321641, 113.19883130197583 28.840287537550466, 113.19882924544534 28.84028764765389, 113.19882718678848 28.840287574585517, 113.19882514699573 28.840287319090372, 113.1988231468646 28.84028688377345, 113.19882120678865 28.84028627307327, 113.19881934654954 28.840285493216733, 113.19881758511362 28.840284552154984, 113.19881594044134 28.840283459483555, 113.19881442930195 28.84028222634347, 113.1988130671022 28.84028086530712, 113.19881196848435 28.840279514163594, 113.19881007373755 28.840276485371113, 113.19880937695321 28.84027503373034, 113.19880743852816 28.840268602344207, 113.19880603281324 28.840265289910644, 113.19880392005169 28.84026228266269, 113.19880118146665 28.84025969621085, 113.19879792234006 28.840257629988532, 113.19879426796572 28.840256163429483, 113.19879035883208 28.840255352914028, 113.19878634522173 28.84025522960156, 113.19878238143369 28.840255798232704, 113.19877861985147 28.84025703694706, 113.19877520508528 28.84025889812355, 113.19877226841221 28.840261310211215, 113.1987555135033 28.84027806511819, 113.19874588610239 28.84028688667639, 113.19874378224966 28.84028915819101, 113.19873376051508 28.840301979889706, 113.19872479346913 28.840311785148916, 113.19870444444446 28.840332134171454, 113.1986939383471 28.84034179529092, 113.19869229543882 28.84034350746714, 113.19868400022735 28.840353331126014, 113.19867247340456 28.84036412075955, 113.19866038832365 28.84037620613278, 113.19865474539174 28.840382152993836)))";
        double[][][][] wktTo4DArray = gisUtil.wktTo4DArray(wkt);
        log.info("4维数组: {}", wktTo4DArray);
    }

    @Test
    void 测试点是否在圆中() {
        Wgs84Point p = new Wgs84Point(100.401807, 23.443696);
        Wgs84Point center = new Wgs84Point(100.27786, 23.60424);
        double radius = 1000.0;// 米
        boolean isIn = gisUtil.inCircle(p, center, radius);
        log.info("点是否在圆中: {}", isIn);
    }

    @Test
    void 测试点是否在矩形中() {
        Wgs84Point p = new Wgs84Point(116.55470301, 40.21296700);
        Wgs84Point p1 = new Wgs84Point(116.55560000, 40.21296700); // 向东偏移约100米
        Wgs84Point p2 = new Wgs84Point(116.55560000, 40.21364248); // 向北偏移约100米
        boolean isIn = gisUtil.inRectangle(p, p1, p2);
        log.info("点是否在矩形中: {}", isIn);
    }

    @Test
    void 测试点是否在多边形中() {
        Geometry geom = gisUtil.toWgs84Geometry(
                "POLYGON((116.55470301 40.21296700, 116.55560000 40.21296700, 116.55560000 40.21364248, 116.55470301 40.21364248, 116.55470301 40.21296700))");

        // 测试多边形内部的点
        Wgs84Point p1 = new Wgs84Point(116.55515000, 40.21330000);
        boolean isIn1 = gisUtil.inGeometry(p1, geom);
        log.info("内部点[116.55515000, 40.21330000]是否在多边形中: {}", isIn1);

        // 测试多边形顶点（边界点）
        Wgs84Point p2 = new Wgs84Point(116.55560000, 40.21364248);
        boolean isIn2 = gisUtil.inGeometry(p2, geom);
        log.info("顶点[116.55560000, 40.21364248]是否在多边形中: {}", isIn2);

        // 测试多边形外部的点
        Wgs84Point p3 = new Wgs84Point(116.55600000, 40.21400000);
        boolean isIn3 = gisUtil.inGeometry(p3, geom);
        log.info("外部点[116.55600000, 40.21400000]是否在多边形中: {}", isIn3);
    }

    @Test
    void 测试两点距离() {
        Wgs84Point p1 = new Wgs84Point(100.401807, 23.443696);
        Wgs84Point p2 = new Wgs84Point(100.27786, 23.60424);
        double distance = gisUtil.haversine(p1, p2);
        log.info("{} 米", distance);

        p1 = new Wgs84Point(116.55470301, 40.21296700);
        p2 = new Wgs84Point(116.55473883, 40.21364248);
        distance = gisUtil.haversine(p1, p2);
        log.info("{} 米", distance);
    }

    @Test
    void 测试1秒间隔001() {
        // 中间有镂空，识别出1个地块
        String did = "EC71BT2406060220";
        String startTime = "20251102154200";
        String endTime = "20251102172202";
        double jobWidth = 1.75;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔002() {
        // 识别出3个地块
        String did = "EC71BT2406060220";
        String startTime = "20251102130028";
        String endTime = "20251102153804";
        double jobWidth = 1.75;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔003() {
        // 乱跑的，这个地块处理有些问题
        String did = "EC73BD2509060398";
        String startTime = "20251103130852";
        String endTime = "20251103151309";
        double jobWidth = 1.0;
        测试拆分数据(did, startTime, endTime, jobWidth);
        // 测试拆分数据(did, startTime, endTime, jobWidth, new
        // SplitRoadParams().setDbScanEpsilon(5.0).setPositiveBuffer(3.0));
    }

    @Test
    void 测试1秒间隔004() {
        // 识别出3个地块，中间有个大石头，有一块地中有一条线被多切割了一点
        String did = "EC71BT2406060220";
        String startTime = "20251103102528";
        String endTime = "20251103150242";
        double jobWidth = 1.75;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔005() {
        // 广西田测，测试地块，1.26亩
        String did = "EC73BD2506050018";
        String startTime = "20251104090717";
        String endTime = "20251104092257";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setCheckWorkingStatus(true));
        // 测试拆分数据(did, startTime, endTime, jobWidth, new
        // SplitRoadParams().setCheckWorkingStatus(true).setPositiveBuffer(1.0));
    }

    @Test
    void 测试1秒间隔006() {
        // 广西田测，测试地块，0.62亩
        String did = "EC73BD2509061335";
        String startTime = "20251104100606";
        String endTime = "20251104101419";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setCheckWorkingStatus(true));
    }

    @Test
    void 计算重复亩数0018_1335() {
        String wkt1 = FileUtil.readUtf8Lines(path + "/EC73BD2506050018_20251104090717_20251104092257_parts.txt").get(2)
                .replace("总WKT: ", "");
        String wkt2 = FileUtil.readUtf8Lines(path + "/EC73BD2509061335_20251104100606_20251104101419_parts.txt").get(2)
                .replace("总WKT: ", "");
        WktIntersectionResult r = gisUtil.intersection(wkt1, wkt2);
        log.info("相交轮廓WKT: {}", r.getWkt());
        log.info("相交面积：{} 亩", r.getMu());
    }

    @Test
    void 测试1秒间隔007() {
        // 识别出2个地块，有一块类似于蝴蝶形状
        String did = "EC73BD2509060248";
        String yyyyMMdd = "20251023";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔008() {
        // 一天轨迹，跑了多个地块，非常分散
        String did = "EC73BD2508220055";
        String yyyyMMdd = "20251013";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔009() {
        // 识别出两个地块
        String did = "NJ4GBQSAX0000687";
        String yyyyMMdd = "20250503";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.7;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试1秒间隔010() {
        // 不会形成作业地块，不是正常的作业轨迹
        String did = "EC73BD2509061335";
        String startTime = "20251029101603";
        String endTime = "20251029102521";
        double jobWidth = 2;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔011() {
        // 识别出了5个地块
        String did = "NJ4GNBSAX0000693";
        String startTime = "20250505080044";
        String endTime = "20250505173658";
        double jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔012() {
        // 识别出了3个地块，有一个非常小的块，被删掉了
        String did = "NJ4GNBSAX0000693";
        String startTime = "20250507073041";
        String endTime = "20250507162457";
        double jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔013() {
        // 识别出1块地
        String did = "NJ4GNBSAX0000693";
        String startTime = "20250509092721";
        String endTime = "20250509111620";
        double jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔014() {
        // 交叉干活，时间点交叉，地块交叉，需要多次调试
        String did = "EC71BT2404140062";
        String yyyyMMdd = "20240426";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔015() {
        // 虽然路很多，但是都不符合地块作业的形态，所以也算不出来亩数
        String did = "NJ4GNBZAX0000160";
        String startTime = "20250603144925";
        String endTime = "20250603155017";
        double jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔016() {
        // 有一个地块由于他是作业关闭状态，所以没有识别出来，因为那个非作业状态上报时间间隔是5秒，一天中有两种上报时间间隔，只能计算上报时间间隔最短的那个
        String did = "NJ4GNBZAX0000273";
        String yyyyMMdd = "20250531";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.3;
        // 测试拆分数据(did, startTime, endTime, jobWidth);
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setDbScanEpsilon(25.0).setNegativeBuffer(3.0)
                .setMinReturnMu(0.1).setCheckWorkingStatus(false));
    }

    @Test
    void 测试1秒间隔017() {
        // 识别出了3块地，有两块地中间因为路还符合了地块作业的形态，所以连上了
        String did = "EC71BT2404140062";
        String yyyyMMdd = "20240427";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.1;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔018() {
        // 无作业轨迹点
        String did = "EC71BT2404140062";
        String yyyyMMdd = "20240501";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.1;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔019() {
        // 识别出2块地
        String did = "EC71BT2404140062";
        String yyyyMMdd = "20240428";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.9;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔020() {
        // 识别出3块地
        String did = "EC71BT2404140062";
        String yyyyMMdd = "20240429";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.9;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔021() {
        // 识别出了多个地块，有一个地块由于非常细的一条，所以抛弃了，有一个地块由于点位密集度不够，断开了。
        String did = "JFT3352503S00207";
        String yyyyMMdd = "20251024";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 4;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔022() {
        // 很多个地块，全都识别出来了，但是有一个地块，边缘少了一点点，多识别出来一块路
        String did = "EC73BD2504110767";
        String startTime = "20250529053827";
        String endTime = "20250529181257";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔023() {
        // 所有地块都识别出来了，但是有一块地连了一些路
        String did = "EC73BD2504110765";
        String startTime = "20250503055242";
        String endTime = "20250503181644";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(5.0));
    }

    @Test
    void 测试1秒间隔024() {
        // 识别出4块地，所有地块都能正确识别
        String did = "EC73BD2504110478";
        String startTime = "20250501071158";
        String endTime = "20250501183529";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔025() {
        // 所有地块都能识别出来
        String did = "EC73BD2504110477";
        String startTime = "20250501071207";
        String endTime = "20250501183550";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔026() {
        // 所有地块都能识别出来
        String did = "EC73BD2503190486";
        String startTime = "20250802055640";
        String endTime = "20250802164456";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔027() {
        // 所有地块都能识别出来
        String did = "EC73BD2504110122";
        String startTime = "20250522065331";
        String endTime = "20250522184733";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔028() {
        // 所有地块都能识别出来
        String did = "EC73BD2504110122";
        String startTime = "20250524115502";
        String endTime = "20250524220139";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔029() {
        // 所有地块都能识别出来
        String did = "EC73BD2504110774";
        String startTime = "20250526072025";
        String endTime = "20250526172848";
        double jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔030() {
        // 所有地块都能识别出来，但是带出来不少路上的亩数
        String did = "EC73BD2504110121";
        String startTime = "20250429063229";
        String endTime = "20250429175943";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(5.0));
    }

    @Test
    void 测试1秒间隔031() {
        // 所有地块都能识别出来
        String did = "EC73BD2503190486";
        String startTime = "20250421063426";
        String endTime = "20250421164529";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔032() {
        // 所有地块都能识别出来
        String did = "EC73BD2503190486";
        String startTime = "20250420065553";
        String endTime = "20250420175721";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔033() {
        // 所有地块都能识别出来
        String did = "EC71BD2501220049";
        String startTime = "20251031085228";
        String endTime = "20251031202509";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔034() {
        // 所有地块都能识别出来
        String did = "NJ4GNBZAX0000273";
        String startTime = "20250601000000";
        String endTime = "20250601235959";
        double jobWidth = 2.3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔035() {
        // 所有地块都能识别出来
        String did = "EC73BD2504030112";
        String startTime = "20250414000000";
        String endTime = "20250414235959";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
        // 测试拆分数据(did, startTime, endTime, jobWidth, new
        // SplitRoadParams().setMinReturnMu(0.58).setNegativeBuffer(4.1));
    }

    @Test
    void 测试1秒间隔036() {
        // 所有地块都能识别出来，但多出来三条路也给算上亩数了
        String did = "EC73BD2504110478";
        String startTime = "20250527000000";
        String endTime = "20250527235959";
        double jobWidth = 2.6;
        // 测试拆分数据(did, startTime, endTime, jobWidth);
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(4.0));
    }

    @Test
    void 测试1秒间隔037() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251122064119";
        String endTime = "20251122172331";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔038() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251123033002";
        String endTime = "20251123172703";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔039() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251121065600";
        String endTime = "20251121175057";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔040() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251120054614";
        String endTime = "20251120171321";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔041() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251113094136";
        String endTime = "20251113164045";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔042() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251110122141";
        String endTime = "20251110172259";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔043() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251110075655";
        String endTime = "20251110113009";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
        // 测试拆分数据(did, startTime, endTime, jobWidth, new
        // SplitRoadParams().setDbScanEpsilon(6.0));
    }

    @Test
    void 测试1秒间隔044() {
        // 所有地块都能识别出来
        String did = "EC73BD2507220006";
        String startTime = "20251122064119";
        String endTime = "20251122172331";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔045() {
        // 所有地块都能识别出来
        String did = "EC73BD2504110747";
        String startTime = "20251111000000";
        String endTime = "20251111235959";
        double jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔046() {
        // 所有地块都能识别出来
        String did = "EC73BD2504110136";
        String startTime = "20251103000000";
        String endTime = "20251103235959";
        double jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setDbScanEpsilon(20.0));
    }

    @Test
    void 测试1秒间隔047() {
        // 所有地块都能识别出来
        String did = "EC73BD2509060268";
        String startTime = "20251111000000";
        String endTime = "20251111235959";
        double jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setDbScanEpsilon(20.0));
    }

    @Test
    void 测试1秒间隔048() {
        // 所有地块都能识别出来
        String did = "EC71BD2501220049";
        String startTime = "20251110072331";
        String endTime = "20251110190400";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试1秒间隔049() {
        // 这个是跨天的，测试一下
        String did = "EC71BD2501220049";
        String startTime = "20251114073955";
        String endTime = "20251115155306";
        double jobWidth = 2.8;
        // 测试拆分数据(did, startTime, endTime, jobWidth);
        测试拆分数据(did, startTime, endTime, jobWidth,
                new SplitRoadParams().setDbScanEpsilon(10.0).setPositiveBuffer(2.2).setNegativeBuffer(5.0));
    }

    @Test
    void 测试10秒间隔001() {
        // 一块地，非常多的路
        String did = "EM9101B8F5AZT0041";
        String yyyyMMdd = "20251027";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试10秒间隔002() {
        // 识别出4块地，有点漏地，给人家算少了
        String did = "EM9101B8F5AZT0041";
        String yyyyMMdd = "20251024";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试10秒间隔003() {
        // 形成不了作业地块，不是正常的作业轨迹
        String did = "EM9101B8F5AZT0041";
        String yyyyMMdd = "20250903";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试10秒间隔004() {
        // 识别出5块地，中间有个环形的地
        String did = "EM9101B8F5AZT0041";
        String yyyyMMdd = "20251025";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
        // 测试拆分数据(did, startTime, endTime, jobWidth, new
        // SplitRoadParams().setDbScanEpsilon(28.0));
    }

    @Test
    void 测试10秒间隔005() {
        // 识别出3个地块
        String did = "EM9101B8F5AZT0041";
        String yyyyMMdd = "20251026";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试10秒间隔006() {
        // 识别出6个地块
        String did = "EM9101B8F5AZT0041";
        String yyyyMMdd = "20251023";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试10秒间隔007() {
        // 就跑了一圈就走了，不符合作业轨迹形态
        String did = "EM9101B8F4AZR0296";
        String yyyyMMdd = "20251101";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试15秒间隔001() {
        // 用户没有点击作业开始和结束，直接使用轨迹计算
        String did = "EC73BD2504030071";
        String startTime = "20250526000000";
        String endTime = "20250526235959";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试() {
        String did = "EC71BD2501220012";
        String startTime = "20251105095338";
        String endTime = "20251106074853";
        double jobWidth = 2.3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试一个巨量的点() {
        String did = "EC73BD2512030018";
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 3;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试TdengineMapper() {
        TdengineMapper mapper = MyBatis.getMapper(TdengineMapper.class);
        List<DP> list = mapper.selectWorkPoints("EC73BD2509060248", LocalDateTimeUtil.parse("2025-10-23T00:00:00"),
                LocalDateTimeUtil.parse("2025-10-23T23:59:59"), true);
        log.info("{}", list.size());
    }

    @Test
    void 测试英轩农装设备1() {
        String did = "YXN26S2403T00066";
        String startTime = "20251223000000";
        String endTime = "20251223235959";
        double jobWidth = 3.5;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试一个EC7设备为啥作业时长24小时这么久() {
        String did = "EC71BD2408230078";
        String yyyyMMdd = "20260314";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试一个为啥拆不出来的() {
        String did = "EC73BD2510300293";
        String yyyyMMdd = "20260310";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 0.9;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        // 测试拆分数据(did, startTime, endTime, jobWidth, new
        // SplitRoadParams().setDbScanEpsilon(8.0).setDbScanMinPoints(3).setPositiveBuffer(5.0).setNegativeBuffer(5.0));
    }

    @Test
    void 测试中耕培土类型1() {
        String did = "EC73BD2512020048";
        String yyyyMMdd = "20260320";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        double jobWidth = 1.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setMinReturnMu(0.1));
    }

    @Test
    void 测试大幅宽1() {
        String did = "EC73BD2504111716";
        String startTime = "20260115000000";
        String endTime = "20260115235959";
        double jobWidth = 20;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setPositiveBuffer(1.0).setNegativeBuffer(1.0));
    }

    @Test
    void 测试全是路的() {
        String did = "NJHYOPWAT0000359";
        String startTime = "20250106150910";
        String endTime = "20250106170301";
        double jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试有一块左上角画不出轮廓的() {
        String did = "EC73BD2512030064";
        String startTime = "20260322000000";
        String endTime = "20260322235959";
        double jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试大幅宽2() {
        String did = "EC73BD2504111716";
        String startTime = "20260115145741";
        String endTime = "20260115150038";
        double jobWidth = 6;
        List<DP> dps = selectWorkPoints(did, LocalDateTimeUtil.parse(startTime, "yyyyMMddHHmmss"),
                LocalDateTimeUtil.parse(endTime, "yyyyMMddHHmmss"));
        List<Wgs84Point> l = new ArrayList<>();
        for (DP dp : dps) {
            Wgs84Point wgs84Point = new Wgs84Point();
            wgs84Point.setGpsTime(dp.getP3014());
            wgs84Point.setLongitude(dp.getP2602());
            wgs84Point.setLatitude(dp.getP2603());
            if (dp.getP3020() != null) {
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP3020() == 1) {// 终端ACC状态,0关闭，1开启
                    wgs84Point.setJobStatus(1);
                }
            }
            if (dp.getP4031() != null) {// 作业标识,1作业,0非作业,2暂停
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP4031() == 1) {
                    wgs84Point.setJobStatus(1);// 作业标识是1，认为是作业
                }
            }
            l.add(wgs84Point);
        }
        FarmPlot farmPlot = gisUtil.getFarmPlot(l, jobWidth);
        log.info("总点数 {}", farmPlot.getClusterPointCount());
        log.info("亩数 {}", farmPlot.getMu());
        log.info("作业时间 {} {}", farmPlot.getStartTime(), farmPlot.getEndTime());
        log.info("WKT: {}", farmPlot.getWkt());
        for (Wgs84Point wgs84Point : l) {
            System.out.println(
                    StrUtil.format("{},{},{}", LocalDateTimeUtil.format(wgs84Point.getGpsTime(), "yyyyMMddHHmmss"),
                            wgs84Point.getLongitude(), wgs84Point.getLatitude()));
        }
    }

    @Test
    void 测试getFarmPlot() {
        String did = "EC71BT2406060220";
        String startTime = "20251102130028";
        String endTime = "20251102153804";
        double jobWidth = 1.75;
        List<DP> dps = selectWorkPoints(did, LocalDateTimeUtil.parse(startTime, "yyyyMMddHHmmss"),
                LocalDateTimeUtil.parse(endTime, "yyyyMMddHHmmss"));
        List<Wgs84Point> l = new ArrayList<>();
        for (DP dp : dps) {
            Wgs84Point wgs84Point = new Wgs84Point();
            wgs84Point.setGpsTime(dp.getP3014());
            wgs84Point.setLongitude(dp.getP2602());
            wgs84Point.setLatitude(dp.getP2603());
            if (dp.getP3020() != null) {
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP3020() == 1) {// 终端ACC状态,0关闭，1开启
                    wgs84Point.setJobStatus(1);
                }
            }
            if (dp.getP4031() != null) {// 作业标识,1作业,0非作业,2暂停
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP4031() == 1) {
                    wgs84Point.setJobStatus(1);// 作业标识是1，认为是作业
                }
            }
            l.add(wgs84Point);
        }
        FarmPlot farmPlot = gisUtil.getFarmPlot(l, jobWidth);
        log.info("总点数 {}", farmPlot.getClusterPointCount());
        log.info("亩数 {}", farmPlot.getMu());
        log.info("作业时间 {} {}", farmPlot.getStartTime(), farmPlot.getEndTime());
    }

    @Test
    void 测试getFarmPlot2() {
        String did = "LFS1032311100736";
        String startTime = "20260116104103";
        String endTime = "20260116153830";
        double jobWidth = 3.5;
        List<DP> dps = selectWorkPoints(did, LocalDateTimeUtil.parse(startTime, "yyyyMMddHHmmss"),
                LocalDateTimeUtil.parse(endTime, "yyyyMMddHHmmss"));
        List<Wgs84Point> l = new ArrayList<>();
        for (DP dp : dps) {
            Wgs84Point wgs84Point = new Wgs84Point();
            wgs84Point.setGpsTime(dp.getP3014());
            wgs84Point.setLongitude(dp.getP2602());
            wgs84Point.setLatitude(dp.getP2603());
            if (dp.getP3020() != null) {
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP3020() == 1) {// 终端ACC状态,0关闭，1开启
                    wgs84Point.setJobStatus(1);
                }
            }
            if (dp.getP4031() != null) {// 作业标识,1作业,0非作业,2暂停
                wgs84Point.setJobStatus(2);// 先设置非作业状态
                if (dp.getP4031() == 1) {
                    wgs84Point.setJobStatus(1);// 作业标识是1，认为是作业
                }
            }
            l.add(wgs84Point);
        }
        FarmPlot farmPlot = gisUtil.getFarmPlot(l, jobWidth);
        log.info("总点数 {}", farmPlot.getClusterPointCount());
        log.info("亩数 {}", farmPlot.getMu());
        log.info("作业时间 {} {}", farmPlot.getStartTime(), farmPlot.getEndTime());
        log.info("中心点 {} {}", farmPlot.getCenterWgs84Point().getLongitude(),
                farmPlot.getCenterWgs84Point().getLatitude());
    }

    @Test
    void 测试15秒1() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC73BD2509060009";
        jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试15秒2() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260330";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC73BD2509060278";
        jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 临时测试() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260329";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC73BD2512220043";
        jobWidth = 2;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 临时测试2() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71BD2408280012";
        jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 临时测试3() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2503240127";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 临时测试4() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260330";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC73BD2512200156";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试水稻插秧() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC73BD2503100003";
        jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试小幅宽1() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2411150076";
        jobWidth = 0.3;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setPositiveBuffer(3.0));
    }

    @Test
    void 测试小幅宽2() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2503240058";
        jobWidth = 0.3;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试小幅宽3() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2503240148";
        jobWidth = 0.3;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试小幅宽4() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260330";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2503240155";
        jobWidth = 0.3;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 疑似15秒() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2411150027";
        jobWidth = 2.8;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试一天两种不同频率() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260325";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC73BD2512220073";
        jobWidth = 2.05;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试一天两种不同频率2() {
        String did;
        double jobWidth;
        String yyyyMMdd = "20260330";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        did = "EC71GD2503240117";
        jobWidth = 2.3;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试一个点比较分散的() {
        String did = "EC71BD2506140030";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 3.61;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试一个大长条() {
        String did = "EC73BD2510300226";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 1.8;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试停车点() {
        String did = "EC71GD2411150028";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.3;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试停车点2() {
        String did = "EC71BD2505090169";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试一个路切不掉的() {
        String did = "EC71GD2411150022";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试一个地块之间有一个小小的路链接没有点位() {
        String did = "EC71GD2503240238";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试孔洞未填补上() {
        String did = "EC73BD2510280021";
        double jobWidth;
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试1秒拆分有问题的() {
        String did = "EC73BD2510300358";
        double jobWidth;
        String yyyyMMdd = "20260326";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 1.7;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 验证测试() {
        String did = "EC73BD2601030101";
        double jobWidth;
        String yyyyMMdd = "20260324";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
    }

    @Test
    void 测试验证2() {
        String did = "EC73BD2502270173";
        double jobWidth;
        String yyyyMMdd = "20260413";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试验证3() {
        String did = "EC73BD2512220168";
        double jobWidth;
        String yyyyMMdd = "20260417";
        /*String startTime = yyyyMMdd + "182523";
        String endTime = yyyyMMdd + "185334";*/
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "185334";
        String endTime = yyyyMMdd + "235959";*/
        jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }


    @Test
    void 测试验证4() {
        String did = "EC73BD2512200062";
        double jobWidth;
        String yyyyMMdd = "20260417";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试验证5() {
        String did = "EC71BD2411180234";
        double jobWidth;
        String yyyyMMdd = "20260416";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 9;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试验证6() {
        String did = "EC71BD2408230043";
        double jobWidth;
        String yyyyMMdd = "20250702";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        jobWidth = 2.5;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试验证7() {
        String did = "EC73BD2510300098";
        double jobWidth;
        String yyyyMMdd = "20251227";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 1.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试时间交叉() {
        String did = "EC73BD2510300173";
        double jobWidth;
        String yyyyMMdd = "20260415";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 2.4;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试时间交叉2() {
        String did = "EC73BD2601070012";
        double jobWidth;
        String yyyyMMdd = "20260417";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 2.6;
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试时间交叉3() {
        String did = "EC71BT2406060209";
        double jobWidth;
        String yyyyMMdd = "20260208";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 2.3;
        //测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(6.0).setAlgorithmIndex(1));
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试bsr() {
        String did = "EC71BT2406060209";
        double jobWidth;
        String yyyyMMdd = "20260208";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 2.3;
        //测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(6.0).setAlgorithmIndex(1));
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试hw() {
        String did = "HWBT142603G00276";
        double jobWidth;
        String yyyyMMdd = "20260914";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 3.5;
        //测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(6.0).setAlgorithmIndex(1));
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 测试EC71BT2406060220() {
        String did = "EC71BT2406060220";
        double jobWidth;
        String yyyyMMdd = "20251103";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        /*String startTime = yyyyMMdd + "215208";
        String endTime = yyyyMMdd + "225126";*/
        jobWidth = 1.75;
        //测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams().setNegativeBuffer(6.0).setAlgorithmIndex(1));
        测试拆分数据(did, startTime, endTime, jobWidth, new SplitRoadParams());
        //测试不拆分数据(did, startTime, endTime, jobWidth);
    }

    @Test
    void 批量测试() {
        for (TestInfo testInfo : JSONUtil.parseArray(ResourceUtil.readUtf8Str("test.json")).toList(TestInfo.class)) {
            if (testInfo.getDebug()) {
                String did = testInfo.getDid();
                String day = testInfo.getDay();
                double width = testInfo.getWidth();
                String startTime = day + "000000";
                String endTime = day + "235959";
                log.info("{} {} {} {} {}", did, day, width, startTime, endTime);
                测试拆分数据(did, startTime, endTime, width, new SplitRoadParams().setDbScanEpsilon(20.0).setDbScanMinPoints(4).setAlgorithmIndex(0));
            }
        }
    }

    @Test
    void 重跑某一日测试() {
        String yyyyMMdd = "20260309";
        String startTime = yyyyMMdd + "000000";
        String endTime = yyyyMMdd + "235959";
        FarmMapper mapper = MyBatis.getMapper(FarmMapper.class);
        List<FarmWorkSplitDay> l = mapper
                .selectFarmWorkSplitDay(DateUtil.parse(yyyyMMdd, "yyyyMMdd").toString("yyyy-MM-dd"));
        for (FarmWorkSplitDay farmWorkSplitDay : l) {
            log.info("{} {}", farmWorkSplitDay.getDid(), farmWorkSplitDay.getJobWidth());
            String did = farmWorkSplitDay.getDid();
            double jobWidth = farmWorkSplitDay.getJobWidth();
            测试拆分数据(did, startTime, endTime, jobWidth);
        }
    }


    @Test
    void 测试sumMU() {
        List<FarmPlot> farmPlots = new ArrayList<>();

        FarmPlot farmPlot1 = new FarmPlot();
        farmPlot1.setMu(0.003);
        farmPlots.add(farmPlot1);

        FarmPlot farmPlot2 = new FarmPlot();
        farmPlot2.setMu(0.003);
        farmPlots.add(farmPlot2);

        BigDecimal sumMu = farmPlots.stream()
                .map(farmPlot -> BigDecimal.valueOf(farmPlot.getMu()))
                .reduce(BigDecimal.ZERO, BigDecimal::add);
        System.out.println(sumMu.doubleValue());
    }


}