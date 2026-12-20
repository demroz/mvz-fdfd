#include "window.hpp"
#include <QApplication>
#include <QCheckBox>
#include <QComboBox>
#include <QSlider>
#include <QTimer>
int main(int argc, char **argv)
{
    QApplication app(argc, argv);
    app.setOrganizationName("mvz");
    app.setApplicationName("FDFD Studio");
    app.setStyle("Fusion");
    mvz::studio::Window window;
    auto args = app.arguments();
    if (args.size() > 1 && !args[1].startsWith("--"))
        window.loadPath(args[1]);
    if (args.contains("--results"))
    {
        int i = args.indexOf("--results");
        if (i + 1 >= args.size())
            return 2;
        try
        {
            window.openResults(args[i + 1]);
        }
        catch (const std::exception &e)
        {
            qCritical("%s", e.what());
            return 2;
        }
    }
    if (args.contains("--vectors"))
    {
        window.findChild<QComboBox *>("fieldDisplay")->setCurrentIndex(1);
        window.findChild<QSlider *>("geometryOpacity")->setValue(18);
        window.findChild<QSlider *>("vectorPhase")->setValue(35);
        window.findChild<QCheckBox *>("showGrid")->setChecked(false);
    }
    if (args.contains("--vector-volume"))
        window.findChild<QComboBox *>("vectorRegion")->setCurrentIndex(1);
    window.show();
    if (args.contains("--screenshot"))
    {
        int i = args.indexOf("--screenshot");
        if (i + 1 >= args.size())
            return 2;
        QString path = args[i + 1];
        QTimer::singleShot(500, &app,
                           [&window, &app, path]
                           {
                               bool ok = window.grab().save(path);
                               app.exit(ok ? 0 : 2);
                           });
    }
    return app.exec();
}
