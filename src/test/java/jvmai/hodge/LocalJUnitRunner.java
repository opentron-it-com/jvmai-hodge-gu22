package jvmai.hodge;

import org.junit.jupiter.api.Test;
import java.lang.reflect.InvocationTargetException;
import java.lang.reflect.Method;

public final class LocalJUnitRunner {
    public static void main(String[] args) throws Exception {
        int passed = 0, failed = 0;
        for (String clsName : args) {
            Class<?> cls = Class.forName(clsName);
            Object instance = cls.getDeclaredConstructor().newInstance();
            for (Method m : cls.getDeclaredMethods()) {
                if (m.isAnnotationPresent(Test.class)) {
                    m.setAccessible(true);
                    try {
                        m.invoke(instance);
                        passed++;
                    } catch (InvocationTargetException ite) {
                        failed++;
                        System.err.println("[FAIL] " + cls.getSimpleName() + "." + m.getName() + " -> " + ite.getCause());
                    }
                }
            }
        }
        System.out.printf("JUnit 5 Local Run Complete: passed=%d, failed=%d%n", passed, failed);
        if (failed > 0) System.exit(1);
    }
}