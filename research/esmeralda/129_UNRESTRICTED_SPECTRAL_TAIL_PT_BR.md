# Etapa 129 — Cauda espectral uniforme em cardinalidade e barreira do corretor positivo

14/12/2026. HEAD lido: 76a4288171a1d4c7f57c67e3201da1a970d66f73 (128); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 123,124,127,128. Nesta etapa obtemos cotas pontuais para o termo espectral central, sem hipótese de rugosidade, inclusive com fatores repetidos. Também demonstramos por que não se pode simplesmente transferir a largura do bracket 128 para a classe irrestrita. Não é demonstração de Legendre.

## 1. Peso multiplicativo uniforme

L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H. Para t na janela aberta, escreva t=prod p^e, a_p=log p/L, r=# {p: e ímpar}. Na classe lambda(t)=1, r é par e >=2 (não há quadrado perfeito na janela). Vale sum e a_p=log t/L<=3 para n>=3. Com P_t(u) da 128, cada fator local com e ímpar é puramente imaginário; com e par é real. Pelas desigualdades |sin x|<=|x| e |cos x|<=1,

    |P_p,e(u)| <= (e+1) min(1,|u| e a_p),  e ímpar;
                  e+1,                    e par.             (1)

Fixe 0<theta<1. Defina função multiplicativa não negativa f_n por f_n(1)=1 e

    f_n(p^e)=(e+1) min(3,e a_p)^theta  se e ímpar,
              e+1                     se e par.

O truncamento em 3 serve para definir f_n em TODOS os inteiros; é inativo para t da janela. Uniformemente em n, f_n(p^e)<= (e+1)^2 e f_n(m)<=tau(m)^2. O teorema de Shiu para intervalos curtos na forma q=1, x=n², y=H, alfa=1/3, fornece

    sum_{n²<t<(n+1)²} f_n(t) <<_theta H/L.                  (2)

A uniformidade em funções dependentes de n é essencial. A introdução de Nair–Tenenbaum (Acta Math. 180 (1998), p.119, observações (a)–(c)) explicita que a constante de Shiu depende somente de A, B, alfa nas condições de crescimento, aqui satisfeitas uniformemente por tau² (tau(m)^2<<_eps m^eps). O fator exponencial exp(sum_{p<=n²}f_n(p)/p) é O_theta(1): usando pi(x)<<x/log x e soma parcial, sum_{p<=n²} (log p)^theta/p <<_theta L^theta. Pode-se igualmente incluir p<=2n². Nenhuma hipótese de distribuição de primos em intervalos de tamanho H entra em (2).

## 2. Cauda superexponencial do termo espectral, sem corte de rugosidade

Por (1) e AM-GM sobre os r pesos e a_p de expoente ímpar,

    |P_t(u)| <= f_n(t) [|u|(3/r)^(1-theta)]^r.             (3)

Use o termo central A^0 da 128, com multiplicador phi_0(s)=phi(s)-(s/2)phi'(s), limitado para k fixo. Se R>=2 inteiro, T>=1, b=T(3/R)^(1-theta)<=1, então para r>=R e 0<u<=T, a potência de (3) é <=b^R (u/T)^R. Integrando u^(R-2) exatamente e usando (2), obtemos

    (1/H) sum_{t: r>=R, lambda(t)=1} W(t)|A^0(t)|
             <<_{theta,k} b^R / [T(R-1)].                 (4)

A soma admite qualquer subconjunto ou máscara adaptativa Q; nenhuma constante depende do corte de rugosidade c. Vale também na presença de expoentes pares grandes. Para theta=1/2, b=T sqrt(3/R); em T fixo, o decaimento em R é mais rápido que exponencial. Para theta fixo arbitrário, o limiar R necessário é da ordem T^(1/(1-theta)). A cota é absoluta e pontual, não um valor médio sobre janelas. Não se atribui (4) ao teorema de Shiu isoladamente: ela usa a ordem de anulação da fase e a restrição de massa logarítmica.

## 3. Fronteira linear da primeira potência prima ímpar, para A^0

Para T>=1 FIXO, use outro peso multiplicativo g_n(1)=1,

    g_n(p^e)=(e+1) T min(3,e a_p)  se e ímpar,
              e+1                  se e par.

Temos g_n(m)<=tau(m)^(1+log_2(3T)), logo os parâmetros de Shiu são uniformes em n (mas podem depender de T). No termo primo g_n(p)<=2T log p/L; sua soma recíproca é O_T(1). De (1), para 0<=u<=T,

    |P_t(u)| <= (u/T)^r g_n(t) <= (u/T)^2 g_n(t).

Em particular, |A^0(t)| <<_k L g_n(t)/T e Shiu dá

    (1/H) sum_{lambda(t)=1} W(t)|A^0(t)| <<_{T,k} 1.       (5)

Se 0<c<=1/4, restrinja aos t com alguma potência prima EXATA p^e||t, e ímpar, p^e<=n^c. Escreva t=p^e m, (m,p)=1, e use multiplicatividade. A soma sobre m é majorada, descartando a coprimalidade, no intervalo x=n²/p^e, y=H/p^e. Temos y>=x^(1/3) para n grande, log x comparável a L, e a soma recíproca nos primos continua O_T(1). Shiu uniformemente dá O_T(H/(p^e L)). Então

    (1/H) sum_{t com tal p^e} W(t)|A^0(t)|
      <<_{T,k} sum_{p^e<=n^c, e ímpar} g_n(p^e)/p^e
      <<_{T,k} c+1/L.                                      (6)

O último passo usa sum_{p<=n^c}log p/p<<1+cL; a série sum_{p,e>=3}(e+1)e log p/p^e é convergente e contribui O_T(1/L). A soma por testemunhas pode contar t várias vezes, o que só aumenta este majorante positivo. Para t livre de quadrados, (6) é precisamente o descarte ABSOLUTO de qualquer fator p<=n^c do termo espectral. Diferentemente de 123, (6) não utiliza os lemas recíprocos assinados 105–108, mas vale só para A^0 e T fixo; (123) continua necessária para o coeficiente A exato. Para repetidos, a condição é sobre p^e, NÃO apenas p. Não se afirma uniformidade em T na constante de (6).

## 4. Obstrução incondicional: não estender a largura da 128 sem rugosidade

Para T>=1 FIXO, k>=2 fixo, considere Q=1 e apenas t livres de quadrados de paridade par. O corretor G da 128 é soma positiva de dobradiças; para |x|<=3,

    g(x)=(1/(2T)) integral_{T|x|}^infty yK_k(y)dy
          >= delta_(T,k)>0.

A positividade estrita da cauda segue de K_k>=0 e de não se anular identicamente em nenhum intervalo. Todos os x_d=log(t/d²)/L têm módulo <=3. Logo G(t)>=delta_(T,k) L (na verdade >=delta L tau(t)). Há densidade inferior positiva de t sf pares no bloco [N²,4N²), por argumento elementar sem PNT: tome inteiros ÍMPARES sf m em [N²,2N²). Há >=N²/2 - N² sum_{d>=3, d ímpar}1/d² - O(N) >=(2/9)N²-O(N), pois a série é <=1/9+1/6. Injete m em t=m se omega(m) par, e t=2m se omega(m) ímpar. As duas imagens são respectivamente ímpares e pares, disjuntas; ambas são sf pares, estritamente maiores que 1. Cada t pertence a exatamente uma janela n=N,...,2N-1. Retirar as bordas de largura rho H em cada janela custa no máximo 6rho N²+O(N) inteiros; escolha rho=.01, então sobra >>N² testemunhas, todas com W>=30rho²(1-rho)². Assim

    (1/N) sum_{N<=n<2N} (1/H_n) sum_{t sf par} W_n(t) G(t)
               >>_{T,k} log N.                             (7)

Usamos H_n<=4N e log n>=log N. Mesmo para sf, a largura irrestrita NÃO é O_T(H) em cada janela, nem em média. Por (5), o termo central A^0 sozinho tem massa absoluta O_T(H), de modo que a majorante A^0+G da 128 também diverge normalizada em média para Q=1, T fixo. Isto não contradiz 128, cuja cota de largura exige P^-(t)>n^c com c fixo; não exclui T móvel, primoriais móveis ou estimativas assinadas do erro. A barreira é específica ao corretor positivo irrestrito. Portanto não podemos substituir a redução 123 e o descarte 122 por uma aplicação global ingênua do bracket 128.

## 5. Fontes, testes e decisão

Fonte primária consultada: M. Nair e G. Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf , p.119 (imagem da página conferida; forma e parâmetros uniformes do teorema de Shiu). Referência original: P. Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. reine angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161. A prévia do editor foi acessada, mas não o enunciado integral original; a forma usada foi conferida em Nair–Tenenbaum. Nenhuma prioridade científica reivindicada.

Código unrestricted_spectral_tail_test.js, corpo run executado duas vezes em V8. Usa theta=.5, T=2, fases de fatores com e par/ímpar e comparação com enumeração de divisores para tau<=512; vetores sintéticos r até 24 e inteiros reais em seis janelas de n=32 a 1024. Quadraturas por ponto médio e fases em ponto flutuante com tolerâncias absolutas; não são certificação formal, nem verificam a assíntota de Shiu. A injeção de (7) foi testada para N=32,64,128 com inteiros exatos representáveis; posição v usa ponto flutuante. A execução deu:

```json
{
  "vectors": 2139,
  "repeated": 886,
  "real": 1995,
  "envelopes": 25668,
  "phaseChecks": 12138,
  "integrals": 84,
  "injected": 8713,
  "interior": 8564
}
```

Decisão: manter rugosidade fixa para o controle do erro, mas tratar o termo espectral principal por pesos multiplicativos, evitando constantes exponenciais na cardinalidade. A redução de cardinalidades (4) só vale para banda finita e não permite escolher c e T arbitrariamente sem conferir as constantes de largura de 124/128. A barreira (7) mostra por que a regularização global sozinha não resolve a passagem ao coeficiente exato. Não houve cota decisiva E_Q/H<2, melhora de R_Q, auditoria independente ou certificação Lean. Legendre e RH permanecem abertos.
