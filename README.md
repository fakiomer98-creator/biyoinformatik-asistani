# Biyoinformatik Asistanı — Otomatik Windows Setup.exe Derleme

Bu paketi GitHub'a yüklediğinizde GitHub Actions (`windows-latest`), Python, PySide6 (QtWebEngine), RDKit, OpenBabel, AutoDock Vina v1.2.7 ve 3Dmol.js bileşenlerini tek bir grafiksel **`Biyoinformatik_Asistani_Setup.exe`** kurulum dosyası haline getirir.

## 4 Adımda `Setup.exe` Üretme

1. [GitHub](https://github.com/new) üzerinden yeni bir depo (repository) oluşturun (Public veya Private fark etmez).
2. Bu ZIP dosyasını bir klasöre çıkarın ve içindeki tüm dosya/klasörleri (`.github` klasörü dahil!) deponuza yükleyin.
   - Web arayüzü `.github` klasörünü gizliyorsa terminalden şu komutlarla tek seferde gönderebilirsiniz:
     ```bash
     git init
     git add .
     git commit -m "Windows Setup.exe derleme"
     git branch -M main
     git remote add origin https://github.com/KULLANICI_ADINIZ/DEPO_ADINIZ.git
     git push -u origin main
     ```
3. GitHub deponuzda üst menüden **Actions** sekmesine girin; **"Windows Setup.exe Derle"** işinin yeşil tik almasını bekleyin (~8–12 dakika).
4. İşin içine tıklayıp sayfanın en altındaki **Artifacts** bölümünden **`Biyoinformatik_Asistani_Setup_EXE`** dosyasını indirin. İçinden çıkan **`Biyoinformatik_Asistani_Setup.exe`** dosyasına herhangi bir Windows bilgisayarda çift tıklayıp kurabilirsiniz (PowerShell, Python veya Conda kurulu olması gerekmez).
